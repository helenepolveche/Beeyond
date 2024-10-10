#!/usr/bin/env Rscript

########################
### 2024-10-09 #########
### H. Polveche ########
########################

### TERMINAL ###

#kallisto quant -i index.idx -o output --pseudobam reads_1.fastq reads_2.fastq > pseudo_alignment.bam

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


### R ###

library(rtracklayer)
library(GenomicRanges)
library(readxl)
library(DNAcopy)
library(tidyverse)
library(Gviz)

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

# Plot de la couverture
plot(coverage_positions, coverage_values, type="l", xlab="Position", ylab="Couverture", main=paste("Couverture pour", transcript_name))
abline(v = infos_transcrit$size_exon, col = "firebrick")

ggplot(dt_RT, aes(x = positions, y = counts)) +
  geom_line(size = 1.5, color = "steelblue") +
  geom_vline(xintercept = infos_transcrit$size_exon, color = "firebrick") +
  geom_line(data = dt_exon, aes(x = positions, y = counts), 
            color = "black", size = 0.5) +
  labs(title = id_name) +
  theme_bw()
  
# Créer un DataTrack pour visualiser la couverture
options(ucscChromosomeNames=FALSE)
track <- DataTrack(range=transcript_coverage, type="histogram", name=paste("Coverage for", transcript_name))

# Afficher la visualisation
plotTracks(track)

# Créer un objet CNA pour la segmentation
coverage_cna <- CNA(genomdat = coverage_values, 
                    chrom = rep(transcript_name, length(coverage_values)), 
                    maploc = start(transcript_coverage), 
                    data.type = "logratio")

# Appliquer la segmentation (méthode CBS)
segmentation <- segment(coverage_cna)

# Visualiser la segmentation
plot(segmentation)

library(changepoint)

x <- c(1, 3, 8, 15, 20)
y <- c(255, 210, 180, 185, 160)

# Calcul des différences successives dans x pour connaître les répétitions
diff_x <- diff(c(x, max(x)+1))  # Ajout de max(x) pour bien prendre en compte la dernière répétition

diff_cov <- diff(c(coverage_positions, max(coverage_positions) + 1))

# Créer le vecteur z en répétant les éléments de y selon diff_x
coverage_large <- rep(coverage_values, times = diff_cov)

# Calculates the optimal positioning and (potentially) number of changepoints for data using the user specified method.
cpt <- cpt.var(coverage_large,method="SegNeigh", Q = 3 , penalty="Manual", pen.value="2*log(n)")  # lui ?
plot(cpt,cpt.width=2)

changepts <- cpts(cpt)


# Plot de la couverture
plot(coverage_positions, coverage_values, type="l", xlab="Position", ylab="Couverture", main=paste("Couverture pour", transcript_name))
abline(v = infos_transcrit$size_exon, col = "firebrick")

ggplot(dt_RT, aes(x = positions, y = counts)) +
  geom_vline(xintercept = c(changepts), color = "gold1", size = 4) +
  geom_vline(xintercept = infos_transcrit$size_exon, color = "red", size = 1) +
  geom_line(size = 1.5, color = "steelblue") +
  geom_line(data = dt_exon, aes(x = positions, y = counts), 
            color = "black", size = 0.5) +
  labs(title = id_name) +
  theme_bw()



