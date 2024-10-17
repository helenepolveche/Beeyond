#!/usr/bin/env Rscript

########################
### 2024-10-09 #########
### H. Polveche ########
########################

### TERMINAL ###

#kallisto quant -i index.idx -o output --pseudobam reads_1.fastq reads_2.fastq > pseudo_alignment.bam

### siDDX5-17 B1 ###

kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -o ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1 \
--pseudobam "/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siDDX5-17_B1_R1_cutadapt_match.fastq.gz" \
"/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siDDX5-17_B1_R2_cutadapt_match.fastq.gz" \
#> ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/pseudo_alignment.bam

# samtools
samtools sort -o ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/pseudoalignments.sort.bam ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/pseudoalignments.bam
samtools index ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/pseudoalignments.sort.bam

#bedtools
bedtools genomecov -bg -ibam ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/pseudoalignments.sort.bam > ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/coverage.bedgraph

LC_COLLATE=C sort -k1,1 -k2,2n -o ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/coverage.bedgraph


#bedGraphToBigWig
# https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64.v369/ 
# cp ~/Téléchargements/bedGraphToBigWig ~/.local/bin/
# dans .bashrc --> export PATH="$PATH:$HOME/.local/bin"
bedGraphToBigWig ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/genome.chrom.sizes_20241010.csv ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/output_20241010.bw

### siDDX5-17 B2 ###

kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -o ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B2 \
--pseudobam "/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siDDX5-17_B2_R1_cutadapt_match.fastq.gz" \
"/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siDDX5-17_B2_R2_cutadapt_match.fastq.gz" \
#> ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/pseudo_alignment.bam

# samtools
samtools sort -o ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B2/pseudoalignments.sort.bam ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B2/pseudoalignments.bam
samtools index ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B2/pseudoalignments.sort.bam

#bedtools
bedtools genomecov -bg -ibam ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B2/pseudoalignments.sort.bam > ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B2/coverage.bedgraph

LC_COLLATE=C sort -k1,1 -k2,2n -o ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B2/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B2/coverage.bedgraph ; \
bedGraphToBigWig ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B2/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/genome.chrom.sizes_20241010.csv ./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B2/output_20241010.bw


### siDDX5-17 B3 ###

kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -o ./data/data20240829/kallisto_pseudobam/siDDX/5Y_siDDX5-17_B3 \
--pseudobam "/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siDDX5-17_B3_R1_cutadapt_match.fastq.gz" \
"/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siDDX5-17_B3_R2_cutadapt_match.fastq.gz" \

# samtools
samtools sort -o ./data/data20240829/kallisto_pseudobam/siDDX/5Y_siDDX5-17_B3/pseudoalignments.sort.bam ./data/data20240829/kallisto_pseudobam/siDDX/5Y_siDDX5-17_B3/pseudoalignments.bam
samtools index ./data/data20240829/kallisto_pseudobam/siDDX/5Y_siDDX5-17_B3/pseudoalignments.sort.bam

#bedtools
bedtools genomecov -bg -ibam ./data/data20240829/kallisto_pseudobam/siDDX/5Y_siDDX5-17_B3/pseudoalignments.sort.bam > ./data/data20240829/kallisto_pseudobam/siDDX/5Y_siDDX5-17_B3/coverage.bedgraph

LC_COLLATE=C sort -k1,1 -k2,2n -o ./data/data20240829/kallisto_pseudobam/siDDX/5Y_siDDX5-17_B3/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/siDDX/5Y_siDDX5-17_B3/coverage.bedgraph ; \
bedGraphToBigWig ./data/data20240829/kallisto_pseudobam/siDDX/5Y_siDDX5-17_B3/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/genome.chrom.sizes_20241010.csv ./data/data20240829/kallisto_pseudobam/siDDX/5Y_siDDX5-17_B3/output.bw


### siGL2 B1 ###

kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -o ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B1 \
--pseudobam "/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siGL2_B1_R1_cutadapt_match.fastq.gz" \
"/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siGL2_B1_R2_cutadapt_match.fastq.gz"

# samtools
samtools sort -o ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B1/pseudoalignments.sort.bam ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B1/pseudoalignments.bam
samtools index ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B1/pseudoalignments.sort.bam

#bedtools
bedtools genomecov -bg -ibam ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B1/pseudoalignments.sort.bam > ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B1/coverage.bedgraph

LC_COLLATE=C sort -k1,1 -k2,2n -o ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B1/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B1/coverage.bedgraph
bedGraphToBigWig ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B1/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/genome.chrom.sizes_20241010.csv ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B1/output.bw

### siGL2 B2 ###

kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -o ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B2 \
--pseudobam "/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siGL2_B2_R1_cutadapt_match.fastq.gz" \
"/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siGL2_B2_R2_cutadapt_match.fastq.gz"

# samtools
samtools sort -o ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B2/pseudoalignments.sort.bam ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B2/pseudoalignments.bam
samtools index ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B2/pseudoalignments.sort.bam

#bedtools
bedtools genomecov -bg -ibam ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B2/pseudoalignments.sort.bam > ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B2/coverage.bedgraph

LC_COLLATE=C sort -k1,1 -k2,2n -o ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B2/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B2/coverage.bedgraph
bedGraphToBigWig ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B2/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/genome.chrom.sizes_20241010.csv ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B2/output.bw

### siGL2 B3 ###

kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -o ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B3 \
--pseudobam "/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siGL2_B3_R1_cutadapt_match.fastq.gz" \
"/media/helene/My Passport/save_helene_xps13/LBMC/2022_xavier/ReadthroughBinCounts/data/fastq/5Y_siGL2_B3_R2_cutadapt_match.fastq.gz"

# samtools
samtools sort -o ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B3/pseudoalignments.sort.bam ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B3/pseudoalignments.bam
samtools index ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B3/pseudoalignments.sort.bam

#bedtools
bedtools genomecov -bg -ibam ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B3/pseudoalignments.sort.bam > ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B3/coverage.bedgraph

LC_COLLATE=C sort -k1,1 -k2,2n -o ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B3/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B3/coverage.bedgraph
bedGraphToBigWig ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B3/coverage.sort.bedgraph ./data/data20240829/kallisto_pseudobam/genome.chrom.sizes_20241010.csv ./data/data20240829/kallisto_pseudobam/siGL2/siGL2_B3/output.bw



### Warning : autres samples factices

################
### Packages ###
################

# sudo apt install libpoppler-cpp-dev

library(rtracklayer)
library(GenomicRanges)
library(readxl)
library(tidyverse)
#library(changepoint)
library(gridExtra)
library(grid)
suppressPackageStartupMessages(library(doFuture, quietly = T, warn.conflicts = F))
library(pdftools)
#suppressPackageStartupMessages(library(progressr, quietly = T, warn.conflicts = F))
#suppressPackageStartupMessages(library(furrr, quietly = T, warn.conflicts = F))

#library(future.apply)

#################
### Functions ###
#################

path_infos <- "./results/siDDX-vs-siGL2_20241007/cond1-vs-cond2_DESeq2_results.xlsx"
dir_cond1 <- "./data/data20240829/kallisto_pseudobam/siDDX"
dir_cond2 <- "./data/data20240829/kallisto_pseudobam/siGL2"
n.worked <- 4
output <- "./results/"

registerDoFuture()
plan(multisession, workers = n.worked)  

options(future.globals.maxSize = 10 * 1024^3)


# convertir l'objet GRanges en Df --> en positions individuelles
gr_to_df <- function(granges_obj) {
  # Extraire les colonnes start, end et score
  starts <- start(granges_obj)
  ends <- end(granges_obj)
  scores <- mcols(granges_obj)$score
  
  # Créer une liste de toutes les positions et les répéter pour chaque range
  positions <- unlist(lapply(seq_along(starts), function(i) seq(starts[i], ends[i])))
  score_list <- unlist(lapply(seq_along(starts), function(i) rep(scores[i], ends[i] - starts[i] + 1)))
  
  # Créer un data frame avec les positions et les scores
  df <- data.frame(position = positions, counts = score_list)
  return(df)
}


plot_cov <- function(bigwig_data, transcript_name, id_name, infos){
  
  transcript_coverage <- bigwig_data[seqnames(bigwig_data) == transcript_name]
  exon_coverage <- bigwig_data[seqnames(bigwig_data) == id_name]
  infos_transcrit <- infos[which(infos$ID == id_name),]
  
  
  dt_RT <- gr_to_df(transcript_coverage)
  dt_exon <- gr_to_df(exon_coverage)
  
  if (nrow(dt_RT) > 0) {

      dt_RT$positions_centered <- dt_RT$position - infos_transcrit$size_exon
      dt_exon$positions_centered <- dt_exon$position - infos_transcrit$size_exon
      
      p <- ggplot(dt_RT, aes(x = positions_centered, y = counts)) +
        geom_vline(xintercept = 0, color = "red", linewidth = 1, alpha = 0.8) +
        geom_col(fill = "steelblue", alpha = 0.8, color = NA) +
        theme_minimal() +
        theme(
          axis.title = element_blank(),      
          plot.title = element_text(hjust = 0.2), 
          panel.border = element_blank() ,    
        ) 
      
      if (nrow(dt_exon) > 0) {
        p <- p + 
          geom_col(data = dt_exon, aes(x = positions_centered, y = counts), 
                   fill = "black", alpha = 0.8, color = NA) 
      }
      # if (max(dt_RT$counts) <= 30){
      #   p <- p + #ylim(0, 30) +
      #     annotate("text", x = -infos_transcrit$size_exon, y = 25, 
      #                                  label = -infos_transcrit$size_exon, color = "black", 
      #                                  vjust = 1 , fontface = "bold") # + 
      # } else {
      #   p <- p +
      #     annotate("text", x = -infos_transcrit$size_exon, y = max(dt_RT$counts) - 10, 
      #              label = -infos_transcrit$size_exon, color = "black", 
      #              vjust = 1 , fontface = "bold")
      #   
      # }
  } else {
    dt_RT <- data.frame(positions_centered = NA, counts = NA )
    dt_RT[1,] <- c(-infos_transcrit$size_exon - 500, 0)
    dt_RT[2,] <- c( infos_transcrit$size_RT - infos_transcrit$size_exon , 0)
    
    p <- ggplot(dt_RT, aes(x = positions_centered, y = counts)) +
      geom_vline(xintercept = 0, color = "red", linewidth = 1, alpha = 0.8) +
      geom_col(fill = "steelblue", alpha = 0.8, color = NA) +
      theme_minimal() +
      theme(
        axis.title = element_blank(),      
        plot.title = element_text(hjust = 0.2), 
        panel.border = element_blank() ,    
       ) +
      # annotate("text", x = 0, y = 25, 
      #          label = -infos_transcrit$size_exon, color = "black", 
      #          vjust = 1 , fontface = "bold")  +
      # #ylim(0, 30) + 
      xlim(dt_RT[1,"positions_centered"], dt_RT[2,"positions_centered"])
    
  }  
  return(list("img"= p, "max"= max(dt_RT$counts) )) 
  
  
}


seg_coverage <- function(path_infos, dir_cond1, dir_cond2, output = "./"){

  print(Sys.time())
  
  infos <- read_excel(path_infos, sheet = "sig")
    
  reps_cond1 <- list.dirs(path = dir_cond1, full.names = TRUE, recursive = FALSE)
  reps_cond2 <- list.dirs(path = dir_cond2, full.names = TRUE, recursive = FALSE)
  reps_cond1_short <- list.dirs(path = dir_cond1, full.names = FALSE, recursive = FALSE)
  reps_cond2_short <- list.dirs(path = dir_cond2, full.names = FALSE, recursive = FALSE)
  
  message("Step 1/3 - Loading BigWig files")
  # Charger les BigWig cond1
  bg_cond1 <- list()
  for (i in 1:length(reps_cond1)){
    bw_file <- paste0(reps_cond1[i], "/output.bw")
    bigwig_data <- import(bw_file) 
    bg_cond1[[length(bg_cond1) + 1]] <- bigwig_data 
    
  }
  names(bg_cond1) <- reps_cond1_short
  
  # Charger les BigWig cond1
  bg_cond2 <- list()
  for (i in 1:length(reps_cond2)){
    bw_file <- paste0(reps_cond2[i], "/output.bw")
    bigwig_data <- import(bw_file) 
    bg_cond2[[length(bg_cond2) + 1]] <- bigwig_data 
    
  }
  names(bg_cond2) <- reps_cond2_short
  
  subDir <- paste0(output, "coverage_img")
  if (!file.exists(subDir)){
    dir.create(file.path(subDir))
    message("create coverage_img directory")
  }
  
  message("Step 2/3 - Generation of coverage images ( per gene )")
  
  foreach(i = 1:50) %dopar% {   #nrow(infos)) %dopar% {
    
  #for ( i in 1:49){  
    id_name <- as.character(infos[i, "ID"])
    #message(id_name)
    #message(i)
    transcript_name <- paste0(id_name, "_RT")
    
    gp1 <- list()
    gm1 <- list()
    for (j in 1:length(bg_cond1)){
      #bigwig_data <- bg_cond1[[j]]
      cond1 <- plot_cov(bigwig_data = bg_cond1[[j]], 
                        transcript_name = transcript_name,
                        id_name = id_name, infos = infos)
     
      gp1[[length(gp1) + 1]] <- cond1$img 
      gm1[[length(gm1) + 1]] <- cond1$max 
      
    }
    names(gp1) <- names(bg_cond1)
    max_1 <- max(unlist(gm1))
    
    gp2 <- list()
    gm2 <- list()
    for (j in 1:length(bg_cond2)){
      #bigwig_data <- bg_cond2[[j]]
      cond2 <- plot_cov(bigwig_data = bg_cond2[[j]], 
                        transcript_name = transcript_name,
                        id_name = id_name, infos = infos)
      
      gp2[[length(gp2) + 1]] <- cond2$img 
      gm2[[length(gm2) + 1]] <- cond2$max 
    }
    names(gp2) <- names(bg_cond2)
    max_2 <- max(unlist(gm2))
    
    max_f <- max(c(max_1, max_2))
    y_max <- max_f + 10  #10^ceiling(log10(max_f))
    
    for (i in 1:length(bg_cond1)){
      gp1[[i]] <- gp1[[i]] + ylim(0, y_max) #+ LAAAAAAAAAAAAAAAAAAA
        # annotate("text", x = -infos_transcrit$size_exon, y = max(dt_RT$counts) - 10, 
        #                        label = -infos_transcrit$size_exon, color = "black", 
        #                        vjust = 1 , fontface = "bold")
    }
    for (i in 1:length(bg_cond2)){
      gp2[[i]] <- gp2[[i]] + ylim(0, y_max)
    }
    
    # gridExtra
    ga_cond1 <- arrangeGrob(grobs = gp1, 
                            nrow = length(gp1), 
                            top = basename(dir_cond1)
    ) 
    
    ga_cond2 <- arrangeGrob(grobs = gp2, 
                            nrow = length(gp2), 
                            top = basename(dir_cond2)
                 )
    
    fl_plots <- arrangeGrob(ga_cond1, ga_cond2,    # essayer arrangeGrob() au lieu de grid.arrange() pour le Rplots.pdf
                                 ncol = 2, top = id_name)
    
    #grid.newpage()
    pdf(paste0(subDir,"/",id_name, ".pdf"), width = 12, height = 4)
        grid.draw(fl_plots)
    invisible(dev.off())
    
  
    
    invisible(gc())
    
  }
  
  message("Step 3/3 - Combine PDF files")
  #Combine all pdf files
  pdf_files <- list.files(path = subDir, pattern = ".*\\.pdf", 
                          full.names = TRUE, recursive = FALSE)
  pdf_combine(input = pdf_files, output = paste0(subDir, "/coverage_plots.pdf"))
  invisible(file.remove(pdf_files))
  print(Sys.time())
}

seg_coverage(path_infos, dir_cond1, dir_cond2, output)
