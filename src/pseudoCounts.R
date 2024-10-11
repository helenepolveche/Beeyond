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


### Warning : autres samples factices

################
### Packages ###
################

library(rtracklayer)
library(GenomicRanges)
library(readxl)
library(tidyverse)
library(changepoint)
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

plot_cov <- function(bigwig_data, transcript_name, id_name, infos){
  
  transcript_coverage <- bigwig_data[seqnames(bigwig_data) == transcript_name]
  exon_coverage <- bigwig_data[seqnames(bigwig_data) == id_name]
  infos_transcrit <- infos[which(infos$ID == id_name),]
  
  coverage_positions <- start(transcript_coverage)
  last_position <- infos_transcrit$size_RT
  coverage_values <- as.numeric(transcript_coverage$score)
  coverage_positions <- c(coverage_positions, last_position)
  coverage_values <- c(coverage_values, coverage_values[length(coverage_values)])
  coverage_values_exons <- as.numeric(exon_coverage$score)
  
  dt_RT <- data.frame(positions = coverage_positions, counts = coverage_values)
  dt_exon <- data.frame(positions = start(exon_coverage) ,  counts = coverage_values_exons)
  
  # Calcul des différences successives dans x pour connaître les répétitions
  diff_cov <- diff(c(coverage_positions, max(coverage_positions) + 1))
  
  # Créer le vecteur en répétant les éléments de couverture selon diff_cov (difference de positions)
  coverage_large <- rep(coverage_values, times = diff_cov)
  
  # Calculates the optimal positioning and (potentially) number of changepoints for data using the user specified method.
  # Q = max changepoints
  suppressWarnings(
    cpt <- cpt.var(coverage_large,method="AMOC", Q = 4 , penalty="Manual", pen.value="2*log(n)") #, penalty="Manual", pen.value="2*log(n)")
  )
  #plot(cpt,cpt.width=2)
  
  changepts <- cpts(cpt)
  
  dt_RT$positions_centered <- dt_RT$positions - infos_transcrit$size_exon
  dt_exon$positions_centered <- dt_exon$positions - infos_transcrit$size_exon
  changepts_centered <- changepts - infos_transcrit$size_exon
  
  p <- ggplot(dt_RT, aes(x = positions_centered, y = counts)) +
    geom_vline(xintercept = c(changepts_centered), color = "gold1", linewidth = 3, alpha = 0.6) +
    geom_vline(xintercept = 0, color = "red", linewidth = 1, alpha = 0.8) +
    geom_line(linewidth = 0.4, color = "steelblue") +
    geom_line(data = dt_exon, aes(x = positions_centered, y = counts), 
              color = "black", linewidth = 0.2) +
    annotate("text", x = -infos_transcrit$size_exon, y = max(dt_RT$counts) - 10, 
             label = -infos_transcrit$size_exon, color = "black", 
             vjust = 1 , fontface = "bold") + 
    annotate("text", x = c(changepts_centered), y = max(dt_RT$counts) - 10 , 
             label = c(changepts_centered), color = "tan2", 
             hjust = -0.3, vjust = 1 , fontface = "bold") + 
    #labs(title = id_name) +
    theme_minimal() +
    theme(
      axis.title = element_blank(),      
      plot.title = element_text(hjust = 0.5), 
      panel.border = element_blank() ,    
    ) 
  
  return(list("img"= p, "changepoints" = changepts_centered))
  
  
}


seg_coverage <- function(path_infos, dir_cond1, dir_cond2, output = "./"){

  
  infos <- read_excel(path_infos, sheet = "sig")
    
  reps_cond1 <- list.dirs(path = dir_cond1, full.names = TRUE, recursive = FALSE)
  reps_cond2 <- list.dirs(path = dir_cond2, full.names = TRUE, recursive = FALSE)
  reps_cond1_short <- list.dirs(path = dir_cond1, full.names = FALSE, recursive = FALSE)
  reps_cond2_short <- list.dirs(path = dir_cond2, full.names = FALSE, recursive = FALSE)
  
  # Charger les BigWig cond1
  bg_cond1 <- list()
  for (i in 1:length(reps_cond1)){
    bw_file <- paste0(reps_cond1[i], "/output_20241010.bw")
    bigwig_data <- import(bw_file) 
    bg_cond1[[length(bg_cond1) + 1]] <- bigwig_data 
    
  }
  names(bg_cond1) <- reps_cond1_short
  
  # Charger les BigWig cond1
  bg_cond2 <- list()
  for (i in 1:length(reps_cond2)){
    bw_file <- paste0(reps_cond2[i], "/output_20241010.bw")
    bigwig_data <- import(bw_file) 
    bg_cond2[[length(bg_cond2) + 1]] <- bigwig_data 
    
  }
  names(bg_cond2) <- reps_cond2_short
  
  subDir <- paste0(output, "coverage_img")
  if (!file.exists(subDir)){
    dir.create(file.path(subDir))
    message("create coverage_img directory")
  }
  
  print(Sys.time())
  foreach(i = 1:nrow(infos)) %dopar% {
  
    
    id_name <- as.character(infos[i, "ID"])
    
    transcript_name <- paste0(id_name, "_RT")
    
    gp1 <- list()
    for (j in 1:length(bg_cond1)){
      bigwig_data <- bg_cond1[[j]]
      cond1 <- plot_cov(bigwig_data = bigwig_data, 
                        transcript_name = transcript_name,
                        id_name = id_name, infos = infos)
     
      gp1[[length(gp1) + 1]] <- cond1$img 
      
    }
    names(gp1) <- names(bg_cond1)
    
    # gridExtra
    ga_cond1 <- arrangeGrob(grobs = gp1, 
                nrow = length(gp1), 
                top = basename(dir_cond1)
                ) 
    
    gp2 <- list()
    for (j in 1:length(bg_cond2)){
      bigwig_data <- bg_cond2[[j]]
      cond2 <- plot_cov(bigwig_data = bigwig_data, 
                        transcript_name = transcript_name,
                        id_name = id_name, infos = infos)
      
      gp2[[length(gp2) + 1]] <- cond2$img 
      
    }
    names(gp2) <- names(bg_cond2)
    
    ga_cond2 <- arrangeGrob(grobs = gp2, 
                            nrow = length(gp2), 
                            top = basename(dir_cond2)
                 )
    
    fl_plots <- grid.arrange(ga_cond1, ga_cond2, 
                                 ncol = 2, top = id_name)
    
    capture.output({
    pdf(paste0(subDir,"/",id_name, ".pdf"), width = 12, height = 4)
        grid.draw(fl_plots)
    dev.off()
    })
    
    }

  #Combine all pdf files
  pdf_files <- list.files(path = subDir, pattern = ".*\\.pdf", 
                          full.names = TRUE, recursive = FALSE)
  pdf_combine(input = pdf_files, output = paste0(subDir, "/coverage_plots.pdf"))
  file.remove(pdf_files)
  print(Sys.time())
}


seg_coverage(path_infos, dir_cond1, dir_cond2, output)
