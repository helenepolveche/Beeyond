#!/usr/bin/env Rscript

########################
### 2023-08-03 #########
### H. Polveche ########
########################



################
### Packages ###
################

library(tidyverse)
library(GenomicRanges)
library(valr)
#library(Rsamtools)
library(rtracklayer)
library(progress) 


#################
### Functions ###
#################




gtfConvert <- function(file, out = "./", suf = "suffix", RT=10000, vec.chr = c(1:23, "X", "Y", "MT")){
  ### file gtf with grep function
  ### e.g : 
  ### grep -P "\tgene\t" Homo_sapiens.GRCh37.75.gtf > Homo_sapiens.GRCh37.75.genes.gtf
  message("Loading GTF file ( 1 / 6 )")
  gtf <- rtracklayer::import(file)
  gtf <- gtf[which(gtf$gene_biotype %in% "protein_coding"),]
  gtf$score <- 0
  gtf$name <- paste0(gtf$gene_name,"_", gtf$gene_id)
  
  
  gtf10kb <- flank(gtf, start = FALSE, width = RT)
  gtf10kb$name <- paste0(gtf10kb$name, "_RT")
  
  message("Export classical Bed file ( 2 / 6 )")
  
  rtracklayer::export(gtf, paste0(out, "Genes_", RT ,"bases_", suf ,".bed"), format="bed") #,object = gtf, genome = "hg19", format = "bed15", name = "GRCh37.75_genes")
  rtracklayer::export(gtf10kb, paste0(out, "GenesAndRT_", RT ,"bases_", suf ,".bed"), format="bed")
  
  gtf.r <- read_bed(paste0(out, "Genes_", RT ,"bases_", suf ,".bed")) %>% 
    filter(chrom %in% vec.chr)
  
  # On ne conserve que les chr canoniques et on place à 0 si strand (-) au lieu de valeur neg
  gtf10kb.r <- read_bed(paste0(out, "GenesAndRT_", RT ,"bases_", suf ,".bed")) %>% 
    filter(chrom %in% vec.chr) %>% 
    mutate(start = if_else(start < 0 , 0, start)) 
  
  gtf10kb.r.val <- as.data.frame(gtf10kb.r) %>% 
    rename(X4 = "symbol" ,
           X6 = "strand")
  gtf.r.val <- as.data.frame(gtf.r) %>% 
    rename(X4 = "symbol" ,
           X6 = "strand")
  
  message(paste0("Create ", RT,"kb extension ( 3 / 6 )"))
  
  # intersection pour avoir les zones RT chevauchant avec des genes
  overl <- valr::bed_intersect(gtf10kb.r.val, gtf.r.val, suffix = c("_10kb", "")) %>% 
    filter(.overlap > 0) %>% 
    filter((strand_10kb == strand)) %>% 
    mutate(end_10kb = if_else(strand_10kb == "+", start, end_10kb)) %>% 
    mutate(start_10kb = if_else(strand_10kb == "-", end, start_10kb)) %>% 
    select(chrom, start_10kb, end_10kb, symbol_10kb, X5_10kb, strand_10kb) %>% 
    filter(start_10kb - end_10kb < 0)
  
  message("Overlap on genes : coordinate correction ( 4 / 6 )")
  
  # on corrige pour que la fin du RT ne soit pas de 10kb mais avant le debut du gene n+1
  gtf10kb.r.val2 <- gtf10kb.r.val 
  pb <- progress_bar$new(format = " [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]", #(:spin)
                         total = nrow(overl),
                         complete = "=",   # Completion bar character
                         incomplete = "-", # Incomplete bar character
                         current = ">",    # Current bar character
                         clear = FALSE,    # If TRUE, clears the bar when finish
                         width = 100)      # Width of the progress bar
  
  for (i in 1:nrow(overl)){
    pb$tick()
    if (overl[i, "symbol_10kb"] %in% gtf10kb.r.val2[,"symbol"]){
      gtf10kb.r.val2[which(gtf10kb.r.val2$symbol %in% 
                             overl[i, "symbol_10kb"]), c("start", "end")] <- overl[i, c("start_10kb", "end_10kb")] 
    }
  }
  
  message("Overlap on genes : Stranded correction ( 5 / 6 )")
  pb <- progress_bar$new(format = " [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]", # (:spin) 
                         total = nrow(gtf10kb.r.val2),
                         complete = "=",   # Completion bar character
                         incomplete = "-", # Incomplete bar character
                         current = ">",    # Current bar character
                         clear = FALSE,    # If TRUE, clears the bar when finish
                         width = 100)      # Width of the progress bar
  
  # On met le debut du RT au meme niveau que le gene associe
  for (i in 1:nrow(gtf10kb.r.val2)){
    pb$tick()
    if(gtf10kb.r.val2[i, "strand"] == "+"){
      gtf10kb.r.val2[i, "start"] <- gtf.r.val[which(gtf.r.val$symbol %in% str_replace(gtf10kb.r.val2[i, "symbol"], "_RT", "")), "start"] #which(gtf.r.val$symbol %in% str_replace(gtf10kb.r.val2[i, "symbol"], "_RT", ""))
      
    } else {
      gtf10kb.r.val2[i, "end"] <- gtf.r.val[which(gtf.r.val$symbol %in% str_replace(gtf10kb.r.val2[i, "symbol"], "_RT", "")), "end"] #which(gtf.r.val$symbol %in% str_replace(gtf10kb.r.val2[i, "symbol"], "_RT", ""))
      
    }
    
    
  }
  
  message("Export Extension Bed file ( 6 / 6 )")
  
  gtf10kb.r.val2 <- rbind(gtf10kb.r.val2, gtf.r.val)
  write_excel_csv(gtf10kb.r.val2, paste0(out, "GenesAndRT_", RT ,"bases_", suf ,".bed"), 
                  delim = "\t", col_names = F, quote="none")  
  
  return(list("Genes" = gtf.r.val, "RT" = gtf10kb.r.val2))
}


### script --vanilla ./src/readthrough_bin.R


#library("optparse")

# option_list = list(
#   make_option(c("-f", "--file"), type="character", default=NULL, 
#               help="dataset file name", metavar="character"),
#   make_option(c("-o", "--out"), type="character", default="out.txt", 
#               help="output file name [default= %default]", metavar="character")
# ); 
# 
# opt_parser = OptionParser(option_list=option_list);
# opt = parse_args(opt_parser);
# 

# if (is.null(opt$file)){
#   print_help(opt_parser)
#   stop("At least one argument must be supplied (input file).n", call.=FALSE)
# }

# ## program...
# df = read.table(opt$file, header=TRUE)
# num_vars = which(sapply(df, class)=="numeric")
# df_out = df[ ,num_vars]
# write.table(df_out, file=opt$out, row.names=FALSE)

#Rscript --vanilla yasrs.R -f iris.txt -o out.txt








### Step 1
#### GTF select gene line
##grep -P "\tgene\t" Homo_sapiens.GRCh37.75.gtf > Homo_sapiens.GRCh37.75.genes.gtf


RT <- 10000
suf <- "titi"
out <- "./results/"
file <- "./data/Homo_sapiens.GRCh37.75.genes.gtf"

### Step 2 : bed pour avoir le gene puis le gene + 10kb
gtfC <- gtfConvert(file <- "./data/Homo_sapiens.GRCh37.75.genes.gtf",
                   out <- "./results/",
                   suf <- "tztz",
                   RT <- 10000,
                   vec.chr = c(1:23, "X", "Y", "MT"))

### Step 3 : création d'un fasta file pour kallisto
## bedtools getfasta -name -fi ~/XPS13-localENS/genomes/Homo_sapiens.GRCh37.dna.primary_assembly.fa -bed GenesAndRT_10000bases_tete.bed -fo Homo_sapiens.GRCh37.GenesAndRT.fasta


### Step 4 : index kallisto (PSMN) v46.2
##  
