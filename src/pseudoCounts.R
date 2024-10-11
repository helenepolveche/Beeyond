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





### R ###

library(rtracklayer)
library(GenomicRanges)
library(readxl)
library(tidyverse)
library(changepoint)
library(gridExtra) # a voir pour assembler les plots ensemble


infos <- read_excel("./results/siDDX-vs-siGL2_20241007/cond1-vs-cond2_DESeq2_results.xlsx")

# Charger le fichier BigWig
bw_file <- "./data/data20240829/kallisto_pseudobam/5Y_siDDX5-17_B1/output_20241010.bw"
bigwig_data <- import(bw_file)

transcript_name <- "PLXNA1_ENSG00000114554_RT"
id_name <- sub("_RT$", "", transcript_name)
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
cpt <- cpt.var(coverage_large,method="SegNeigh", Q = 3 , penalty="Manual", pen.value="2*log(n)")
plot(cpt,cpt.width=2)

changepts <- cpts(cpt)

dt_RT$positions_centered <- dt_RT$positions - infos_transcrit$size_exon
dt_exon$positions_centered <- dt_exon$positions - infos_transcrit$size_exon
changepts_centered <- changepts - infos_transcrit$size_exon

p <- ggplot(dt_RT, aes(x = positions_centered, y = counts)) +
  geom_vline(xintercept = c(changepts_centered), color = "gold1", size = 4, alpha = 0.6) +
  geom_vline(xintercept = 0, color = "red", size = 1, alpha = 0.8) +
  geom_line(size = 0.4, color = "steelblue") +
  geom_line(data = dt_exon, aes(x = positions_centered, y = counts), 
            color = "black", size = 0.2) +
   annotate("text", x = -infos_transcrit$size_exon, y = max(dt_RT$counts) - 10, 
            label = -infos_transcrit$size_exon, color = "black", 
            vjust = 1 , fontface = "bold") + 
  annotate("text", x = c(changepts_centered), y = max(dt_RT$counts) - 10 , 
           label = c(changepts_centered), color = "tan2", 
           hjust = -0.3, vjust = 1 , fontface = "bold") + 
  labs(title = id_name) +
  theme_minimal() +
  theme(
    axis.title = element_blank(),      
    plot.title = element_text(hjust = 0.5), 
    panel.border = element_blank() ,    
  ) 
# gridExtra
grid.arrange(p, 
             nrow = 1, heights = unit(c(6), "cm"))

png(paste0("./results/", id_name, "_siDDX5-17_B1.png"), width = 3000, height = 800, res = 300)
p
dev.off()

