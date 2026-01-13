#!/usr/bin/env Rscript

########################
### 2024-10-09 #########
### H. Polveche ########
########################

################
### Params #####
################

set.seed(123) # Random reproducible

library(optparse)

option_list = list(
  make_option(c("-x", "--path_infos"), type="character", default=NULL,
              help="xlsx files output `DEG_2cond.R`", metavar="character"),
  make_option(c("-a", "--cond1"), type="character", default=NULL,
              help="condition 1 repertory", metavar="character"),
  make_option(c("-b", "--cond2"), type="character", default=NULL,
              help="condition 2 repertory ", metavar="character"),
  make_option(c("-w", "--bwpath"), type="character", default=NULL,
              help="pseudobam kallisto results directories.", metavar="character"), #bwdir
  make_option(c("-B", "--binsize"), type="double", default=50,
              help="bin size Threshold [default= %default]", metavar="integer"),
  make_option(c("-m", "--thresholdmean"), type="integer", default=2,
              help="minimum average value of counts on the bin (B). If (n) bins are below the value, then there is no more RT. [default= %default]", metavar="integer"),
  make_option(c("-n", "--nconsecutive"), type="integer", default=2,
              help="Number of bins to check with the minimum mean expression value. [default= %default]", metavar="integer"),
  make_option(c("-o", "--out"), type="character", default="./",
              help="output repertory [default= %default]", metavar="character"),
  make_option(c("-t", "--threads"), type="integer", default=1,
              help="Number of process parallelization [default= %default]", metavar="integer")
);

opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);

# cat("Arguments fournis :\n")
# print(str(opt))
if (is.null(opt$threads) || is.na(opt$threads)) {
  stop("Erreur : nombre de threads invalide (option -t).")
}

################
### Packages ###
################

# sudo apt install libpoppler-cpp-dev

suppressPackageStartupMessages(library(rtracklayer, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(GenomicRanges, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(readxl, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(tidyverse, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(gridExtra, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(grid, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(doFuture, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(pdftools, quietly = T, warn.conflicts = F))
suppressPackageStartupMessages(library(zoo, quietly = T, warn.conflicts = F))


#################
### Functions ###
#################

n.worked <- opt$threads

registerDoFuture()
plan(multisession, workers = n.worked)  

options(future.globals.maxSize = 5 * 1024^3)


# convertir l'objet GRanges en Df --> en positions individuelles
gr_to_df <- function(granges_obj) {
  # colonnes start, end et score
  starts <- start(granges_obj)
  ends <- end(granges_obj)
  scores <- mcols(granges_obj)$score
  
  # liste de toutes les positions et les répéter pour chaque range
  positions <- unlist(lapply(seq_along(starts), function(i) seq(starts[i], ends[i])))
  score_list <- unlist(lapply(seq_along(starts), function(i) rep(scores[i], ends[i] - starts[i] + 1)))
  
  # df avec les positions et les scores
  df <- data.frame(position = positions, counts = score_list)
  
  # toutes les positions, de façon continue
  full_range <- seq(min(starts), max(ends))
  if ( length(full_range) != nrow(df)){
    #  positions manquantes 
    missing_positions <- setdiff(full_range, positions)
    
    #  dataframe pour les positions manquantes avec counts = 0
    missing_df <- data.frame(position = missing_positions, counts = 0)
    
    
    df_full <- rbind(df, missing_df)
    df_full <- df_full[order(df_full$position), ]
  } else {
    df_full <- df
  }
  return(df_full)
}

bin_cons <- function(dt_RT_min_size_ex, bin_size = 50, threshold_mean = 2, n_consecutive = 2){
  # Creer des bins fonction des positions
  
  if ( nrow(dt_RT_min_size_ex) > bin_size){
    dt_RT_min_size_ex <- dt_RT_min_size_ex %>%
      mutate(bin = cut(position, breaks = seq(0, max(position), by = bin_size), 
                       include.lowest = TRUE, labels = FALSE))
    #dt_RT_min_size_ex <- orient_df(dt_RT_min_size_ex, strand = strand_i, L = Lregion)
  } else {
    dt_RT_min_size_ex <- dt_RT_min_size_ex %>% 
      mutate(bin = 1)
  }
  # Calcule de la moyenne par bin
  bin_means <- dt_RT_min_size_ex %>%
    group_by(bin) %>%
    summarise(mean_count = mean(counts)) %>%
    ungroup() %>%
    mutate(under_threshold = mean_count <= threshold_mean)
  
  # package zoo, fenetre glissante de taille n ( = bin consecutif n)
  consecutive_bins <- which(rollapply(bin_means$under_threshold, width = n_consecutive, 
                                      FUN = all, fill = NA, align = 'left'))
  
  if(length(consecutive_bins) == 0){
    
    result <- dt_RT_min_size_ex[ nrow(dt_RT_min_size_ex), "position"]
  } else {
    dt_RT_0 <- dt_RT_min_size_ex[which(dt_RT_min_size_ex$bin %in% consecutive_bins[1]),]
    result <- dt_RT_0[1, "position"]
  }
  
  return(result)
}

#coord flip + trier
orient_df <- function(df, L, strand){
  if (nrow(df) == 0) return(df)
  if (!is.na(strand) && strand == "-") {
    df$position <- (L - df$position + 1)
    df <- df[order(df$position), , drop = FALSE]
  }
  df
}

plot_cov <- function(bigwig_data, transcript_name, id_name, infos, 
                     bin_size, threshold_mean, n_consecutive ){
  
  transcript_coverage <- bigwig_data[seqnames(bigwig_data) == transcript_name]
  exon_coverage <- bigwig_data[seqnames(bigwig_data) == id_name]
  infos_transcrit <- infos[which(infos$ID == id_name),]
  
  gene_strand <- as.character(infos_transcrit$strand[1]) 
  L_region <- as.numeric(infos_transcrit$size_RT) # largeur totale
  
  if (length(transcript_coverage) != 0 ){
    
    dt_RT <- gr_to_df(transcript_coverage)
    dt_RT <- orient_df(dt_RT, L_region, gene_strand)
    
    # Si le RT ne commence pas à la position 0 de l'exon
    nbr_start_RT <- dt_RT[ 1, "position"]

    if ( (gene_strand == "+") & (nbr_start_RT <= infos_transcrit$size_exon) ){
      dt_RT_min_size_ex <- dt_RT[(infos_transcrit$size_exon - (nbr_start_RT-1) ):nrow(dt_RT),] %>% 
        mutate(position = position - infos_transcrit$size_exon)
    }  else if ( (gene_strand == "-") & ( nrow(dt_RT) >= infos_transcrit$size_exon) ) {
      dt_RT_min_size_ex <- dt_RT[ (infos_transcrit$size_exon):nrow(dt_RT) ,] 
      dt_RT_min_size_ex[, "position"] <- c(0:(nrow(dt_RT_min_size_ex)-1) )
        
    } else {
      dt_RT_min_size_ex <-  as.data.frame(matrix(nc=2, nr=0))
      colnames(dt_RT_min_size_ex) <- c("position", "counts")
      dt_RT_min_size_ex[1, ] <- c(NA, NA)    
    }
    
    
    if ( !is.na(dt_RT_min_size_ex[1, "position"] ) && dt_RT_min_size_ex[1, "position"] == 0 ){ 
      end_RT <- bin_cons(dt_RT_min_size_ex, bin_size = bin_size,
                         threshold_mean = threshold_mean, n_consecutive = n_consecutive) 
    } else {
      end_RT <- 0
    }
    
    
    
  } else {
    dt_RT <- as.data.frame(matrix(nc=2, nr=0))
    colnames(dt_RT) <- c("position", "counts")
    end_RT <- 0
  }
  
  
  if (length(exon_coverage) != 0){
    dt_exon <- gr_to_df(exon_coverage)
    dt_exon <- orient_df(dt_exon, L_region, gene_strand) # flip si strand -
  } else {
    dt_exon <- as.data.frame(matrix(nc=2, nr=0))
    colnames(dt_exon) <- c("position", "counts")
  }
  
  
  if (nrow(dt_RT) > 0) {
    
    dt_RT$positions_centered <- dt_RT$position - infos_transcrit$size_exon
    if(gene_strand == "+"){
      dt_exon$positions_centered <- dt_exon$position - infos_transcrit$size_exon
    } else {
      dt_exon$positions_centered <- dt_exon$position - (infos_transcrit$size_RT ) #- infos_transcrit$size_exon)
    }
    
    p <- ggplot(dt_RT, aes(x = positions_centered, y = counts)) +
      geom_col(fill = "steelblue", alpha = 0.85, color = NA) +
      theme_minimal() +
      theme(
        axis.title = element_blank(),      
        plot.title = element_text(hjust = 0.2), 
        panel.border = element_blank() ,    
      ) 
    if (!is_null(end_RT)){
      p <- p +
        geom_vline(xintercept = end_RT, color = "gold2", linewidth = 1.5, alpha = 0.8) 
    } else {
      p <- p + 
        geom_vline(xintercept = 0, color = "gold2", linewidth = 1.5, alpha = 0.8) 
    }
    p <- p +
      geom_vline(xintercept = 0, color = "red", linewidth = 1, alpha = 0.8) 
    
    if (nrow(dt_exon) > 0) {
      p <- p + 
        geom_col(data = dt_exon, aes(x = positions_centered, y = counts), 
                 fill = "black", alpha = 0.6, color = NA) 
    } 
  } else {
    dt_RT <- data.frame(positions_centered = NA, counts = NA )
    dt_RT[1,] <- c(-infos_transcrit$size_exon - 500, 0)
    dt_RT[2,] <- c( (infos_transcrit$size_RT - infos_transcrit$size_exon ), 0)
    
    p <- ggplot(dt_RT, aes(x = positions_centered, y = counts)) +
      geom_vline(xintercept = 0, color = "red", linewidth = 1, alpha = 0.8) +
      geom_col(fill = "steelblue", alpha = 0.8, color = NA) +
      theme_minimal() +
      theme(
        axis.title = element_blank(),      
        plot.title = element_text(hjust = 0.2), 
        panel.border = element_blank() ,    
      ) 
    
  }  
  return(list("img"= p, "max"= max(dt_RT$counts), "end_RT"= end_RT )) 
  
  
}

find_bw_files <- function(subdirs) {
  bw_files <- file.path(subdirs, basename(subdirs))
  bw_files <- paste0(bw_files, ".bw")
  # Vérification que le fichier existe
  bw_files[file.exists(bw_files)]
}

seg_coverage <- function(path_infos, bw_dir, dir_cond1, dir_cond2, output = "./",
                         bin_size = 50, threshold_mean = 2, 
                         n_consecutive = 2){
  
  message(paste0( "Start : ", Sys.time()))
  
  infos <- read_excel(path_infos, sheet = "sig")
  
  subdirs <- list.dirs(path = bw_dir, full.names = TRUE, recursive = FALSE)
  subdirs_cond1 <- subdirs[grepl(dir_cond1, basename(subdirs))]
  subdirs_cond2 <- subdirs[grepl(dir_cond2, basename(subdirs))]
  files_cond1 <- find_bw_files(subdirs_cond1)
  files_cond2 <- find_bw_files(subdirs_cond2)
  
  names_cond1 <- sub("\\.bw$", "", basename(files_cond1))
  names_cond2 <- sub("\\.bw$", "", basename(files_cond2))
  
  message("Step 1/3 - Loading BigWig files")
  # Charger les BigWig cond1
  bg_cond1 <- lapply(files_cond1, import)
  names(bg_cond1) <- names_cond1
  
  bg_cond2 <- lapply(files_cond2, import)
  names(bg_cond2) <- names_cond2
  
  subDir <- paste0(output, "coverage_img")
  if (!file.exists(subDir)){
    dir.create(file.path(subDir))
    message("create coverage_img directory")
  }
  
  message("Step 2/3 - Generation of coverage images ( per gene )")
  
  df_endRT <- as.data.frame(matrix(nc= 1 + (length(bg_cond1) + length(bg_cond2) ), 
                                   nr = nrow(infos) ))
  colnames(df_endRT) <- c("RT_name", names(bg_cond1), names(bg_cond2) )
  df_endRT[, 1] <- infos[, "ID"]
  
  
  silent_output <- foreach(i = 1:nrow(infos)) %dopar% {   #nrow(infos)) %dopar% {
    
    #for (i in 950:1100){
    id_name <- as.character(infos[i, "ID"])
    #message(id_name)
    #message(i)
    transcript_name <- paste0(id_name, "_RT")
    
    gp1 <- list()
    gm1 <- list()
    gend1 <- list()
    for (j in 1:length(bg_cond1)){
      #bigwig_data <- bg_cond1[[j]]
      cond1 <- plot_cov(bigwig_data = bg_cond1[[j]], 
                        transcript_name = transcript_name,
                        id_name = id_name, infos = infos,
                        bin_size = bin_size, threshold_mean = threshold_mean, 
                        n_consecutive = n_consecutive)
      
      gp1[[j]] <- cond1$img 
      gm1[[j]] <- cond1$max 
      gend1[[j]] <- cond1$end_RT 
      
      
    }
    names(gend1) <- names(bg_cond1)
    names(gp1) <- names(bg_cond1)
    #max_1 <- max(unlist(gm1))
    
    gp2 <- list()
    gm2 <- list()
    gend2 <- list()
    for (j in 1:length(bg_cond2)){
      #bigwig_data <- bg_cond2[[j]]
      cond2 <- plot_cov(bigwig_data = bg_cond2[[j]], 
                        transcript_name = transcript_name,
                        id_name = id_name, infos = infos,
                        bin_size = bin_size, threshold_mean = threshold_mean, 
                        n_consecutive = n_consecutive)
      
      gp2[[j]] <- cond2$img 
      gm2[[j]] <- cond2$max 
      gend2[[j]] <- cond2$end_RT 
    }
    names(gend2) <- names(bg_cond2)
    names(gp2) <- names(bg_cond2)
    #max_2 <- max(unlist(gm2))
    
    y_max <- max(c(unlist(gm2), unlist(gm1))) + 10
    #10^ceiling(log10(max_f))
    
    for (k in 1:length(bg_cond1)){
      gp1[[k]] <- gp1[[k]] + ylim(0, y_max) + 
        xlim( as.numeric( -1 *  (ceiling(  infos[i, "size_exon"] / 10) * 10) ) , as.numeric(infos[i, "size_RT"] + 10)) +
        annotate("text", x = as.numeric(- infos[i, "size_exon"]) ,
                 y = y_max - round(x = (y_max * 10 / 100), digits = 0 ),
                 label = as.numeric( - (infos[i, "size_exon"]-1)), color = "black",
                 vjust = 1 , fontface = "bold")
      if ( ! is_null(gend1[[k]])){
        gp1[[k]] <- gp1[[k]] + 
          annotate("text", x = gend1[[k]] ,
                   y = y_max - round(x = (y_max * 10 / 100), digits = 0 ),
                   label = gend1[[k]], color = "orange",
                   vjust = 1, hjust = -1 , fontface = "bold") 
        #df_endRT[which(df_endRT$RT_name == id_name), which( colnames(df_endRT) == names(bg_cond1)[k] ) ] <- gend1[[k]]
        #print(id_name)
        #print(df_endRT[which(df_endRT$RT_name == id_name), ])
      }
      
    }
    for (k in 1:length(bg_cond2)){
      gp2[[k]] <- gp2[[k]] + ylim(0, y_max) +
        xlim( as.numeric( -1 * (ceiling(  infos[i, "size_exon"] / 10) * 10) ) , as.numeric(infos[i, "size_RT"] + 10)) +
        annotate("text", x = as.numeric(- infos[i, "size_exon"]) ,
                 y = y_max - round(x = (y_max * 10 / 100), digits = 0 ),
                 label = as.numeric(- (infos[i, "size_exon"]-1)), color = "black",
                 vjust = 1, fontface = "bold")
      if ( ! is_null(gend2[[k]])){
        gp2[[k]] <- gp2[[k]] + 
          annotate("text", x = gend2[[k]] ,
                   y = y_max - round(x = (y_max * 10 / 100), digits = 0 ),
                   label = gend2[[k]], color = "orange",
                   vjust = 1 , hjust = -1, fontface = "bold") 
        #df_endRT[which(df_endRT$RT_name == id_name), which( colnames(df_endRT) == names(bg_cond2)[k] ) ] <- gend2[[k]]
        #print(id_name)
        #print(df_endRT[which(df_endRT$RT_name == id_name), ])
      }
    }

    # gridExtra
    invisible(pdf(paste0(subDir,"/",id_name, ".pdf"), width = 12, height = 4))
    grid.draw(arrangeGrob(arrangeGrob(grobs = gp1, 
                                      nrow = length(gp1), 
                                      top = basename(dir_cond1)),
                          arrangeGrob(grobs = gp2, 
                                      nrow = length(gp2), 
                                      top = basename(dir_cond2)
                          ),   
                          ncol = 2, top = id_name))
    #grid.draw(fl_plots)
    invisible(dev.off())
    invisible(gc())
    
    list(
      RT_name = id_name,
      end_RT = c(gend1, gend2)
    ) # on conserve cette info depuis le foreach
    
    #NULL # Permet à la boucle foreach de ne pas collecter d'informations
    
  }
  invisible(gc())
  
  # silent_output contient une liste (1 élément par id gene)
  for (res in silent_output) {
    if (is.null(res)) next
    i_row <- which(df_endRT$RT_name == res$RT_name)
    if (length(i_row) == 0) next
    
    for (nm in names(res$end_RT)) {
      if (!is.null(res$end_RT[[nm]])) {
        df_endRT[i_row, nm] <- res$end_RT[[nm]]
      }
    }
  }
  
  print(head(df_endRT))
  print(tail(df_endRT))
  write.csv2(df_endRT, paste0( subDir, "coordinates_endRT_bySamples.csv"), row.names = FALSE)
  
  message("Step 3/3 - Combine PDF files")
  
  #Combine all pdf files
  pdf_files <- list.files(path = subDir, pattern = ".*\\.pdf", 
                          full.names = TRUE, recursive = FALSE)
  ## Contourner l'erreur too many files avec la fonction pdf_combine()
  batch_size <- 100
  combined_files <- list()
  for (i in seq(1, length(pdf_files), by = batch_size)) {
    
    batch_files <- pdf_files[i:min(i + batch_size - 1, length(pdf_files))]
    combined_file <- paste0(subDir, "/combined_batch_", ceiling(i / batch_size), ".pdf")
    invisible(pdf_combine(batch_files, output = combined_file))
    combined_files <- c(combined_files, combined_file)
  }
  invisible(pdf_combine(combined_files, output = paste0(subDir, "/coverage_plots.pdf")))
  invisible(file.remove(pdf_files))
  combined_pdf <- list.files(path = subDir, pattern = "^combined_batch.*\\.pdf$", full.names = TRUE)
  invisible(file.remove(combined_pdf))
  
  message(paste0( "Done : ", Sys.time()))
}


# path_infos <- "./data/data_to_FM/testGlm_siDDX-vs-siGL2cond1-vs-cond2_DESeq2_results.xlsx"
# dir_cond1 <- "siDDX"
# dir_cond2 <- "siGL2"
# bw_dir <- "./results_GRCh38_20251001/kallisto"
# n.worked <- 2
# output <- "./data/data_to_FM/"
# bin_size <- 50
# threshold_mean <-  2
# n_consecutive <- 2
# 
# seg_coverage(path_infos = path_infos,
#              dir_cond1 = dir_cond1,
#              dir_cond2 = dir_cond2,
#              output = output,
#              bin_size = bin_size ,
#              bw_dir = bw_dir ,
#              threshold_mean = threshold_mean,
#              n_consecutive = n_consecutive )

seg_coverage(path_infos = opt$path_infos, 
             dir_cond1 = opt$cond1, 
             dir_cond2 = opt$cond2, 
             output = opt$out, 
             bin_size = opt$binsize , 
             bw_dir = opt$bwpath ,
             threshold_mean = opt$thresholdmean, 
             n_consecutive = opt$nconsecutive )

plan(sequential)