#!/usr/bin/env Rscript

########################
### 2023-08-03 #########
### H. Polveche ########
########################


################
### Params #####
################

# library(optparse)
# 
# option_list = list(
#   make_option(c("-f", "--file"), type="character", default=NULL,
#               help="GTF File", metavar="character"),
#   make_option(c("-o", "--out"), type="character", default="./",
#               help="output repertory [default= %default]", metavar="character"),
#   make_option(c("-s", "--suffix"), type="character", default="readtrhough",
#               help="A suffix to specify your results [default= %default]", metavar="character"),
#   make_option(c("-r", "--RT"), type="integer", default=10000,
#               help="Size of Readthrough search zone after last gene exon (#bases) [default= %default]", metavar="number"),
#   make_option(c("-c", "--chr"), type="character", default="1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,X,Y,MT",
#               help="List of chromosomes you want to keep (default: humain chr) [default= %default]")
# );
# 
# opt_parser = OptionParser(option_list=option_list);
# opt = parse_args(opt_parser);
# 
# 
# if (is.null(opt$file)){
#   print_help(opt_parser)
#   stop("At least one argument must be supplied (input GTF file).n", call.=FALSE)
# }



################
### Packages ###
################

suppressPackageStartupMessages(library(tidyverse, quietly = T, warn.conflicts = F))
#suppressPackageStartupMessages(library(progress, quietly = T, warn.conflicts = F) )
library(doFuture)

library(DESeq2)



#################
### Functions ###
################# 

format_table_RT_1file <- function(file = "./abundance.tsv", name = "toto" ){
  ### file abundance kallisto output
  ### passer de 1 colonne a 2 colonne gene et gene_RT
  
  kal <- read.csv2(file, header = T, sep = "\t", dec = ".") %>% 
    select(target_id, est_counts) %>% 
    mutate( RTdetect = str_detect(string = target_id, pattern = "_RT$"))
  
  kal.genes <- kal %>% 
    filter( RTdetect == FALSE) %>% 
    select(target_id, est_counts)
  colnames(kal.genes)[2] <- name
  
  kal.RT <- kal %>% 
    filter( RTdetect == TRUE) %>% 
    select(target_id, est_counts) %>% 
    mutate(target_id = str_replace(target_id, "_RT", "") )
  colnames(kal.RT)[2] <- paste0(name,"_RT")
  
  res <- merge(kal.genes, kal.RT, by = "target_id")
  
  return(res)
}

# commun_expression <- function(words){
#   ### words : string vector 
#   ### find common expression
#   
#   words.split <- strsplit(words, '')
#   words.split <- lapply(words.split, `length<-`, max(nchar(words)))
#   words.mat <- do.call(rbind, words.split)
#   common.substr.length <- which.max(apply(words.mat, 2, function(col) !length(unique(col)) == 1)) - 1
#   reg.ex <- substr(words[1], 1, common.substr.length)
#   
#   return(reg.ex) 
# }

format_tables_toDESeq2 <- function(dir = "./"){
  ### dir : directory with kallisto folders
  
  if ( !(dir.exists(dir)) ){
    stop(paste0("The directory '", dir,"' does not exist."))
  }
  
  list_dir <- list.files(path = dir, full.names = F)
  
  dfs <- foreach(i = 1:length(list_dir), .combine=cbind)  %dopar% #, .combine=cbind)
    format_table_RT_1file(file = paste0(dir, list_dir[i], "/abundance.tsv"), name = list_dir[i] )
  
  colnames(dfs)[1] <- "ID"
  dfs <- dfs %>% 
    select(!target_id)
  
  dfs[ ,c(2:ncol(dfs))] <- round( dfs[ ,c(2:ncol(dfs))] )
  
  #reg.ex <- commun_expression(list_dir)
  coldata <- data.frame( sampleName = colnames(dfs)[c(2:ncol(dfs))], condition = rep(c("canonical", "RT"), (ncol(dfs) - 1)/2))
  rownames(coldata) <- coldata$sampleName
  
  return(list("counts" = dfs, "coldata" = coldata)) 
}




#################
### __main__ ####
################# 


mat <- format_tables_toDESeq2(dir = "./data/kallisto/")

### DESeq2 a partir des resultats de format_tables_toDESeq2()


