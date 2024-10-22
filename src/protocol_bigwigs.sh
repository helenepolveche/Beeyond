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

