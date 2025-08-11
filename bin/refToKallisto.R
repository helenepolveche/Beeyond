#!/usr/bin/env Rscript

########################
### 2024-02-19 #########
### H. Polveche ########
########################


################
### Params #####
################

library(optparse)

option_list = list(
   make_option(c("-f", "--file"), type="character", default=NULL,
               help="GTF File", metavar="character"),
   make_option(c("-o", "--out"), type="character", default="./",
               help="output repertory [default= %default]", metavar="character"),
   make_option(c("-s", "--suffix"), type="character", default="readtrhough",
               help="A suffix to specify your results [default= %default]", metavar="character"),
   make_option(c("-r", "--RT"), type="integer", default=10000,
               help="Size of Readthrough search zone after last gene exon (#bases) [default= %default]", metavar="number"),
   make_option(c("-e", "--nbr_exons"), type="integer", default=1,
               help="Minimum number of exons for each gene [default= %default]", metavar="number"),
   make_option(c("-m", "--size_mini_lastexon"), type="integer", default=1,
               help="Minimum size of last exon for each gene [default= %default] bp ", metavar="number"),
   make_option(c("-c", "--chr"), type="character", default="1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,X,Y,MT",
               help="List of chromosomes you want to keep (default: humain chr) [default= %default]"),
    make_option(c("-t", "--threads"), type="integer", default=1,
                help="Number of process parallelization [default= %default]")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

options(progressr.enable = TRUE)

if (is.null(opt$file)){
   print_help(opt_parser)
   stop("At least one argument must be supplied (input GTF file).n", call.=FALSE)
}

 n.worked <- opt$threads


################
### Packages ###
################

suppressPackageStartupMessages(library(tidyverse, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(GenomicRanges, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(valr, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(rtracklayer, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(progress, quietly = T, warn.conflicts = F) )
suppressPackageStartupMessages(library(GenomicFeatures, quietly = T, warn.conflicts = F) )
suppressPackageStartupMessages(library(doFuture, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(progressr, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(furrr, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(openxlsx, quietly = T, warn.conflicts = F))

#################
### Functions ###
################# 

registerDoFuture()
plan(multisession, workers = n.worked)  


calculate_exon_size <- function(exon_name, exonsRank) {
  exon <- exonsRank[which(exonsRank$exon_name %in% exon_name),]  # Extraire le dernier exon GRanges
  exon_size <- width(exon) # 'width' donne la taille des éléments GRanges directement
  return(exon_size)
}

gtfConvert <- function(file, out , suf, RT, chr, nbr_exons, size_mini_lastexon){
  ### file RAW gtf
  
  
  # # Mesurer le temps de début
  # start_time <- Sys.time()
  
  vec.chr <- str_split(chr, ",")
  vec.chr <- vec.chr[[1]]
  
  message(paste0("Loading & convert GTF file - Genes with >= ", nbr_exons ," exons ( 1 / 6 )"))
  gtf.raw <- rtracklayer::import(file)
  gtf <- gtf.raw[which(gtf.raw$gene_biotype %in% c("protein_coding", "pseudogene", "lincRNA", "lncRNA",
                                                   "processed_transcript") & gtf.raw$type %in% "exon"),]
  gtf$score <- 0
  gtf$name <- paste0(gtf$gene_name,"_", gtf$gene_id)
  
  gtf.genes <- gtf.raw[which(gtf.raw$gene_biotype %in% c("protein_coding", "pseudogene", "lincRNA", 
                               "processed_transcript") & gtf.raw$type %in% "gene"),]
  gtf.genes$score <- 0
  gtf.genes$name <- paste0(gtf.genes$gene_name,"_", gtf.genes$gene_id)

  TxDB <- txdbmaker::makeTxDbFromGRanges(gtf.raw)
  exonsRank <- exonsBy(TxDB, by = "gene")
  exonsRank.prot <- exonsRank[c(unique(gtf$gene_id))]
  
  # Selection des genes qui ont au moins 1 nbr_exons exons
  sizeE <- elementNROWS(exonsRank.prot)
  exonsRank.prot <- exonsRank.prot[c(names(sizeE[which(sizeE >= nbr_exons)]))]
  
  message("Finding last exons")
  
  # Initialiser les handlers de la barre de progression
  handlers(global = TRUE)
  #handlers("debug")
  handlers(handler_progress(
    format = " [:bar] :percent [Elapsed time: :elapsedfull || ETA : :eta] ",
    clear = FALSE,
    show_after = 0 ,  # Afficher immédiatement la barre
    width = 100)
  )
  
   # Utiliser progressr::with_progress pour ajouter une barre de progression
  with_progress({
    p <- progressor(steps = length(exonsRank.prot ) )
    
    lastExons <- future_imap(exonsRank.prot, ~ {  # Utiliser furrr::future_imap pour paralléliser la fonction imap
      p() # Mettre à jour la barre de progression
      exons <- .x
      # fonctions GenomicRanges 
      if (as.character(strand(exons)[1]) == "-") {
        exon_name <- as.character(mcols(exons)$exon_name[1])  # mcols() métadonnées #  nom de l'exon de la liste 
      } else {
        exon_name <- as.character(mcols(exons)$exon_name[length(exons)])
      }
       exon_size <- calculate_exon_size(exon_name, exons) # Trouver l'exon correspondant dans l'objet GRanges par son nom et calculer sa taille
       
       setNames(list(exon_name = exon_name, exon_size = exon_size), .y)
    }, .options = furrr_options(seed = TRUE))  # reproductibility
  })
  
  # noms des exons
  exon_names <- lapply(lastExons, function(x) x[[1]])  # Extrait le premier sous-élément de chaque liste
  # tailles des exons
  exon_sizes <- lapply(lastExons, function(x) x[[2]])  # Extrait le deuxième sous-élément de chaque liste
  
  
  lastExons <- unlist(exon_names)
  exon_sizes <- unlist(exon_sizes)
  
  mini_sizes <- exon_sizes[which(exon_sizes > size_mini_lastexon)] # Filtre sur la taille minimal de l'exon ( defaut 1) 
  lastExons <- lastExons[c(names(mini_sizes))]
  
  exon_sizes_df <- data.frame(ExonName = names(mini_sizes), ExonSize = mini_sizes)
  
  gtf <- gtf[which(gtf$exon_id %in% c(lastExons) & gtf$gene_id %in% c(names(lastExons))),]
  gtf <- unique(gtf)
  gtf.genes <- gtf.genes[which(gtf.genes$gene_id %in% c(gtf$gene_id)),]
  
  # Il n'y a que les coordonnées des 10k bases RT
  gtf10kb <- flank(gtf, start = FALSE, width = RT)
  gtf10kb$name <- paste0(gtf10kb$name, "_RT")
  
  message("Export classical Bed file ( 2 / 6 )")
  
  rtracklayer::export(gtf, paste0(out, "LastExons_", RT ,"bases_", suf ,".bed"), format="bed") #,object = gtf, genome = "hg19", format = "bed15", name = "GRCh37.75_genes")
  rtracklayer::export(gtf10kb, paste0(out, "RT_", RT ,"bases_", suf ,".bed"), format="bed")
  rtracklayer::export(gtf.genes, paste0(out, "Genes_", RT ,"bases_", suf ,".bed"), format="bed")
  
  gtf.r <- read_bed(paste0(out, "LastExons_", RT ,"bases_", suf ,".bed")) %>% 
    dplyr::filter(chrom %in% vec.chr)
  
  gtf.g <- read_bed(paste0(out, "Genes_", RT ,"bases_", suf ,".bed")) %>% 
    dplyr::filter(chrom %in% vec.chr)
  
  # On ne conserve que les chr canoniques et on place à 0 si strand (-) au lieu de valeur neg
  gtf10kb.r <- read_bed(paste0(out, "RT_", RT ,"bases_", suf ,".bed")) %>% 
    dplyr::filter(chrom %in% vec.chr) %>% 
    dplyr::mutate(start = if_else(start < 0 , 0, start)) 
  
  gtf10kb.r.val <- as.data.frame(gtf10kb.r) %>% 
    rename("name" = "symbol")
  gtf.r.val <- as.data.frame(gtf.r) %>% 
    rename("name" = "symbol")
  gtf.g.val <- as.data.frame(gtf.g) %>% 
    rename("name" = "symbol")
  
  message(paste0("Create ", RT,"kb extension ( 3 / 6 )"))
  
  # intersection pour avoir les zones RT chevauchant avec des genes et avoir la nouvelle taille
  overl <- valr::bed_intersect(gtf10kb.r.val, gtf.g.val, suffix = c("_10kb", "")) %>% 
    dplyr::filter(.overlap > 0) %>% 
    dplyr::filter((strand_10kb == strand)) %>% 
    dplyr::mutate(end_10kb = if_else(strand_10kb == "+", start, end_10kb)) %>% 
    dplyr::mutate(start_10kb = if_else(strand_10kb == "-", end, start_10kb)) %>% 
    dplyr::select(chrom, start_10kb, end_10kb, symbol_10kb, score_10kb, strand_10kb) %>% 
    dplyr::filter(start_10kb - end_10kb < 0)
  
  message("Overlap on genes : coordinate correction ( 4 / 6 )")
  
  # on corrige pour que la fin du RT ne soit pas de 10kb mais avant le debut du gene n+1
  gtf10kb.r.val2 <- gtf10kb.r.val 
  pb <- progress_bar$new(format = " [:bar] :percent [Elapsed time: :elapsedfull || ETA : :eta]", #(:spin)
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
  pb <- progress_bar$new(format = " [:bar] :percent [Elapsed time: :elapsedfull || ETA : :eta]", # (:spin) 
                         total = nrow(gtf10kb.r.val2),
                         complete = "=",   # Completion bar character
                         incomplete = "-", # Incomplete bar character
                         current = ">",    # Current bar character
                         clear = FALSE,    # If TRUE, clears the bar when finish
                         width = 100)      # Width of the progress bar
  
  # On garde les coordonnees des RT uniquement
  write_excel_csv(gtf10kb.r.val2, paste0(out, "RT-Only_correctedStartGenes_", RT ,"bases_", suf ,".bed"), 
                  delim = "\t", col_names = F, quote="none")
  
  # On met le debut du RT au meme niveau que le gene associe
  for (i in 1:nrow(gtf10kb.r.val2)){
    pb$tick()
    if(gtf10kb.r.val2[i, "strand"] == "+"){
      gtf10kb.r.val2[i, "start"] <- gtf.r.val[which(gtf.r.val$symbol %in% str_replace(gtf10kb.r.val2[i, "symbol"], "_RT", "")), "start"] 
    } else {
      gtf10kb.r.val2[i, "end"] <- gtf.r.val[which(gtf.r.val$symbol %in% str_replace(gtf10kb.r.val2[i, "symbol"], "_RT", "")), "end"] 
    }
  }
  
  message("Export Extension Bed file ( 6 / 6 )")

  gtf10kb.r.val2 <- rbind(gtf10kb.r.val2, gtf.r.val)
  write_excel_csv(gtf10kb.r.val2, paste0(out, "GenesAndRT_", RT ,"bases_", suf ,".bed"), 
                  delim = "\t", col_names = F, quote="none")  
  
  gtf10kb.r.val2.df.size <- gtf10kb.r.val2 %>% 
    mutate(size = abs(start - end))
  
  # write_excel_csv(gtf10kb.r.val2.df.size, paste0(out, "GenesAndRT_infos_", RT ,"bases_", suf ,".xlsx"), 
  #                 delim = "\t", col_names = T, quote="none") 
  
  write.xlsx(gtf10kb.r.val2.df.size, 
             file = paste0(out, "GenesAndRT_infos_", RT ,"bases_", suf ,".xlsx"))
  write.table(gtf10kb.r.val2.df.size[,c("symbol", "size")], 
              file = paste0(out, "genome.chrom.sizes_", suf ,".csv"),
              sep = "\t", col.names = FALSE)
  
  # # Mesurer le temps de fin
  # end_time <- Sys.time()
  # 
  # time_taken <- end_time - start_time
  # cat("Temps total utilisé : ", time_taken, "seconds\n")
  
}


#################
### __main__ ####
################# 

# opt <- list()
# opt$file <- "./data/Homo_sapiens.GRCh37.75.gtf"
# opt$out <- "./results/"
# opt$suffix <- "20240828_tests"
# opt$RT <- 10000
# opt$chr <- "1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,X,Y,MT"
# opt$nbr_exons <- 1
# opt$threads <- 6
# opt$size_mini_lastexon <- 1

# file =  opt$file
# out  =  opt$out
# suf  =  opt$suffix
# RT   =  opt$RT 
# chr  =  opt$chr
# nbr_exons = opt$nbr_exons
# size_mini_lastexon = opt$size_mini_lastexon

gtfC <- gtfConvert(file =  opt$file ,
                   out  =  opt$out ,
                   suf  =  opt$suffix ,
                   RT   =  opt$RT , 
                   chr  =  opt$chr,
                   nbr_exons = opt$nbr_exons,
                   size_mini_lastexon = opt$size_mini_lastexon
)


