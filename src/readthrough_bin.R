#!/usr/bin/env Rscript

########################
### 2023-07-24 #########
### H. Polveche ########
########################

### script --vanilla ./src/readthrough_bin.R


#################
### Variables ###
#################

fileIN <- "./data/readthrough_range.bed"
#pathOUT <- "./results/"
n.worked <- 6
#suffix <- "toto"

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

################
### Packages ###
################

library(tidyverse)
library(progress) # progress bar
library(doFuture) # parallelism


##############
### Config ###
##############


set.seed(123) # Random reproducible

registerDoFuture()
plan(cluster, workers = n.worked)
#plan(multisession, workers = n.worked)

#################
### Functions ###
#################

bed <- read.csv2(fileIN, sep ="\t", header = F)


# bedVar <- bed
# suf <- suffix
normalize.stranded <- function(bedVar, suf = "suf", pathOUT = "./"){
  ### bedVar : tableau de sortie du programme python ReadThrough X. Gand
  ### suf : suffix to output bed
  ### https://gitbio.ens-lyon.fr/xgrand/readthrough/-/tree/master/
  vec.chr <- c(1:23, "X", "Y", "MT")
  
  dt <- data.frame(bedVar, start.exon=NA, end.exon=NA, region500=NA, 
                   end.rt = NA, V14=NA, V15=NA)
  dt <- dt %>% 
    mutate(start.exon = case_when(V6 == "+" ~ V9,
                                  V6 == "-" ~ V10
                                  )) %>% 
    mutate(end.exon = case_when(V6 == "+" ~ V10,
                                V6 == "-" ~ V9
                                )) %>% 
    mutate(region500 = case_when(V6 == "+" ~ V2,
                                V6 == "-" ~ V3
                                )) %>%
    mutate(end.rt = case_when(V6 == "+" ~ V3,
                              V6 == "-" ~ V2
                                )) %>% 
    mutate(V14 = case_when(V6 == "+" ~ V2,
                          V6 == "-" ~ V3
                                )) %>%
    mutate(V15 = case_when(V6 == "+" ~ V3,
                          V6 == "-" ~ V2
                                )) %>% 
    select(V1, V4, V6, V7, start.exon, end.exon, region500, end.rt, V14, V15) %>% 
    rename("chr" = "V1",
           "strand" = "V6",
           "gene_symbol" = "V7",
           "ENSG" = "V4") %>% 
    filter(chr %in% vec.chr)
  
  bedT <- dt[,c("chr", "V14", "V15", "gene_symbol")]
  colnames(bedT) <- c("chr","start","end",  "gene_symbol")
  dt <- dt %>% 
    select(chr, strand, gene_symbol, ENSG, start.exon, end.exon, region500, end.rt)
  write_tsv(bedT, paste0(pathOUT,"Regions10500bases_toBedtools_", suf, ".bed"), col_names = F )
  write_excel_csv(dt, paste0(pathOUT,"Regions10500bases_Coordinates_infos_", suf, ".csv"), delim = ";" )
 
  return(list("table" = dt, "bed" = bedT))
}



OneGeneBin <- function(bedT, tab, bin = 50){
  if (  ((abs(bedT[1, "start"] - bedT[1, "end"])) %% bin) %in% 0){
    stra <- tab[1, "strand"] 
    end.ex <- tab[1, "end.exon"]
    repet <- abs(bedT[1, "start"] - bedT[1, "end"]) / bin + 1
    tabi <- as.data.frame(matrix(nc=8, nr = repet -1))
    colnames(tabi) <- c("chr", "start", "end", "bin", "strand", "gene_symbol", "ENSG", "category")
    tabi[, "gene_symbol"] <- rep(tab[1, "gene_symbol"], repet -1)
    tabi[, "chr"] <- rep(tab[1, "chr"], repet -1)
    tabi[, "ENSG"] <- rep(tab[1, "ENSG"], repet -1)
    tabi[, "strand"] <- rep(stra, repet -1)
    
    if(stra == "+"){
      bin2 <- bin
    } else {
      bin2 <- (-1) * bin
    }
    vec <- seq(bedT[1, "start"], bedT[1, "end"], by = bin2)
    tabi[, "start"] <- vec[1:(repet-1)]
    tabi[, "end"] <- vec[2:repet] - 1
    tabi[, "bin"] <- seq(1:(repet-1))
    tabi <- tabi %>% 
      mutate(category = case_when(stra == "+" ~ ifelse(end.ex >= start, "EXON", "RT"),
                                  stra == "-" ~ ifelse(end.ex >= start, "RT", "EXON")))
    
  }
  #tabi
}



vars <- normalize.stranded(bedVar = bed, suf = "titi", pathOUT = "./results/")

# bin <- 50

bintab <- function(vars, bin = 50, n.worked = 6, suf = "suf", pathOUT = "./"){
  tab <- vars$table
  bedT <- vars$bed

  # tabo <- foreach(i = 1:nrow(tab) ) %dopar% {
  #   OneGeneBin(bedT[i, ], tab[i, ], bin = 50)
  # }  

    # pb <- progress_bar$new(
  #   format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
  #   total = nrow(tab),    # 100 
  #   width = 60)
  # 
  # #progress_letter <- rep(LETTERS[1:10], 10) 
  # 
  # progress <- function(){
  #   pb$tick() #tokens = list(letter = progress_letter[n]))
  # } 
  # 
  # opts <- list(progress = progress)
  
  tabo <- foreach(i = 1:nrow(tab)) %dopar% { #, .combine = rbind, .options.snow = progress) %dopar% {
    OneGeneBin(bedT[i, ], tab[i, ], bin = 50)
  } 

  tabo <- compact(tabo)
  df <- dplyr::bind_rows(tabo)
  
  write_tsv(df, paste0(pathOUT,"Regions_", bin, "bins_", 
                         suf, ".bed"), col_names = F )
  write_excel_csv(df, paste0(pathOUT,"Regions_", bin, "bins_", suf, ".csv"), delim = ";" )

 return(df)

}

df.bin <- bintab(vars = vars, bin = 50, suf = "tata", pathOUT = "./results/")







### Filtrer le fichier BAM a partir du bed créé
## bedtools intersect -a BAM/DDX_6_aligned_sorted.bam -b toBedtools_toto.bed 
##    > results/DDX6_filter.bam

### index
## samtools index DDX6_filter.bam




















####################
### Progress Bar ###
####################

n_iter <- 200
pb <- progress_bar$new(format = "(:spin) [:bar] :percent [Elapsed time: :elapsedfull || Estimated time remaining: :eta]",
                       total = n_iter,
                       complete = "=",   # Completion bar character
                       incomplete = "-", # Incomplete bar character
                       current = ">",    # Current bar character
                       clear = FALSE,    # If TRUE, clears the bar when finish
                       width = 200)      # Width of the progress bar

for(i in 1:n_iter) {
  
  # Updates the current state
  pb$tick()
  
  #---------------------
  # Code to be executed
  #---------------------
  
  Sys.sleep(0.1) # Remove this line and add your code
  
  #---------------------
  
}






