
## Manual usage of each step 

- R Packages :    
  
  | Source        | Package           | Description                                                                 |
  |---------------|-------------------|-----------------------------------------------------------------------------|
  | **Bioconductor** | `txdbmaker`        | Generate transcript annotations from GTF                                    |
  |               | `GenomicFeatures` | Transcript model management                                                 |
  |               | `GenomicRanges`   | Genomic intervals and operations                                            |
  |               | `rtracklayer`     | I/O for GTF, BED, WIG, etc.                                                 |
  |               | `DESeq2`          | Differential expression analysis (bulk RNA-seq)                             |
  | **CRAN**      | `tidyverse`       | Data science suite: ggplot2, dplyr, readr, etc.                             |
  |               | `optparse`        | Parse command-line options in R scripts                                     |
  |               | `valr`            | Genomic interval operations (like BEDtools)                                 |
  |               | `progress`        | Text-based progress bars                                                    |
  |               | `progressr`       | Unified progress reporting                                                  |
  |               | `doFuture`        | Parallel backend for foreach                                                |
  |               | `furrr`           | Parallel purrr-style operations                                             |
  |               | `future`          | Core infrastructure for parallel processing                                 |
  |               | `openxlsx`        | Read/write Excel files without Java                                         |
  |               | `viridis`         | Color scales for visualizations                                             |
  |               | `gplots`          | Enhanced plotting functions                                                 |
  |               | `pdftools`        | Extract and merge PDF content                                               |
  |               | `gridExtra`       | Arrange multiple grid-based plots                                           |
  |               | `zoo`             | Infrastructure for regular and irregular time series                        |
  | **Other**     | `littler`         | Lightweight R scripting (includes `install2.r` for Docker builds)          |
  
  
  Tools : 
  - R ( 4.5.1 )  
- bedtools ( 2.31.1 )
- kallisto ( 0.48.0 )  
- bedGraphToBigWig 

### Docker Files

```
docker pull polvechehelene/r_processes:latest
docker pull polvechehelene/bedtools_bwtools:latest
docker pull polvechehelene/kallisto_quant:latest
```

### Step 1 

Obtaining a bed file to get the coordinates of each last exon and exon + 10kb 
(For biotypes : <i>protein_coding</i>, <i>pseudogene</i>, <i>lincRNA</i>, <i>lncRNA</i>, <i>processed_transcript</i> )

```
Rscript --vanilla -e "source('./bin/refToKallisto.R')" --help
Usage: %prog [options]


Options:
  -f CHARACTER, --file=CHARACTER
GTF File

-o CHARACTER, --out=CHARACTER
output repertory [default= ./]

-s CHARACTER, --suffix=CHARACTER
A suffix to specify your results [default= readtrhough]

-r NUMBER, --RT=NUMBER
Size of Readthrough search zone after last gene exon (#bases) [default= 10000]
  
  -e NUMBER, --nbr_exons=NUMBER
  Minimum number of exons for each gene [default= 1]
  
  -m NUMBER, --size_mini_lastexon=NUMBER
  Minimum size of last exon for each gene [default= 1] bp 
  
  -c CHR, --chr=CHR
  List of chromosomes you want to keep (default: human chr) [default= 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,X,Y,MT]
  
  -t THREADS, --threads=THREADS
  Number of process parallelization [default= 1]
  
  -h, --help
  Show this help message and exit
  
  ``` 
  
  Example : 
    
    ``` 
  Rscript --vanilla -e "source('./src/refToKallisto.R')" -f "./data/Homo_sapiens.GRCh37.75.gtf" -o "./results/" -s "20250925" -t 6
  
  Loading & convert GTF file - Genes with >= 1 exons ( 1 / 6 )
  Finding last exons
  [==============================================================] 100% [Elapsed time:  5m || ETA:  0s] 
  Export classical Bed file ( 2 / 6 )
  Create 10000kb extension ( 3 / 6 )
  Overlap on genes : coordinate correction ( 4 / 6 )
  [======================================================] 100% [Elapsed time: 00:00:33 || ETA :  0s]
  Overlap on genes : Stranded correction ( 5 / 6 )
  [======================================================] 100% [Elapsed time: 00:01:55 || ETA :  0s]
  Export Extension Bed file ( 6 / 6 ) 
  ``` 
  
  
  ### Step 2  
  
  Creation of a fasta file for kallisto  
  
  ```
  
  bedtools getfasta -nameOnly -fi ~/[PATH]/genomes/Homo_sapiens.GRCh37.dna.primary_assembly.fa -bed ./results/GenesAndRT_10000bases_20250925.bed -fo ./results/Homo_sapiens.GRCh37.GenesAndRT.fasta
  
  ```
  
  ### Step 3     
  
  Index & quant kallisto v0.48.0
  
  ```
  
  kallisto index -i ./kallisto_idx/GRCh37_GenesAndRT  ./genome/Homo_sapiens.GRCh37.GenesAndRT.fasta
  
  kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 16 -o kallisto/5Y_siDDX5-17_B1 fastq/5Y_siDDX5-17_B1_R1_cutadapt_match.fastq.gz fastq/5Y_siDDX5-17_B1_R2_cutadapt_match.fastq.gz --pseudobam
  
  kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 16 -o kallisto/5Y_siDDX5-17_B2 fastq/5Y_siDDX5-17_B2_R1_cutadapt_match.fastq.gz fastq/5Y_siDDX5-17_B2_R2_cutadapt_match.fastq.gz --pseudobam
  
  kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 16 -o kallisto/5Y_siDDX5-17_B3 fastq/5Y_siDDX5-17_B3_R1_cutadapt_match.fastq.gz fastq/5Y_siDDX5-17_B3_R2_cutadapt_match.fastq.gz --pseudobam
  
  
  kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 16 -o kallisto/5Y_siGL2_B1 fastq/5Y_siGL2_B1_R1_cutadapt_match.fastq.gz fastq/5Y_siGL2_B1_R2_cutadapt_match.fastq.gz --pseudobam
  
  kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 16 -o kallisto/5Y_siGL2_B2 fastq/5Y_siGL2_B2_R1_cutadapt_match.fastq.gz fastq/5Y_siGL2_B2_R2_cutadapt_match.fastq.gz --pseudobam
  
  kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 16 -o kallisto/5Y_siGL2_B3 fastq/5Y_siGL2_B3_R1_cutadapt_match.fastq.gz fastq/5Y_siGL2_B3_R2_cutadapt_match.fastq.gz --pseudobam
  
  ```
  
  ### Step 4   
  
  A FINIR   
  
  Bam to Bw   
  ```
  bedtools genomecov -bg -ibam "${bam}" | sort -k1,1 -k2,2n > "${sample_id}/${sample_id}.bedGraph"
  bedGraphToBigWig "${sample_id}/${sample_id}.bedGraph" "${chrom_sizes}" "${sample_id}/${sample_id}.bw"
  ``` 
  
  ### Step 5  
  
  Formatting counting tables and detecting readthroughs using DESeq2 R Packages
  
  ```
  RRscript --vanilla -e "source('./bin/DEG_RT.R')" --help
  Usage: %prog [options]
  
  
  Options:
    -d CHARACTER, --dir=CHARACTER
  Directory with kallisto folders
  
  -o CHARACTER, --out=CHARACTER
  output repertory [default= ./]
  
  -f NUMBER, --lfch=NUMBER
  log2FoldChange Threshold [default= 4]
  
  -t THREADS, --threads=THREADS
  Number of process parallelization [default= 1]
  
  -h, --help
  Show this help message and exit
  
  ```
  
  Example  
  
  ``` 
  
  Rscript --vanilla ./src/DEG_RT.R -d "./results/kallisto/siDDX/" -o "./results/siDDX/" -t 6 -f 4
  - Formatting input files
  - DEG analysis
  converting counts to integer mode
  estimating size factors
  estimating dispersions
  gene-wise dispersion estimates
  mean-dispersion relationship
  final dispersion estimates
  fitting model and testing
  
  
  |Log2FoldChange| Threshold > 4
  Number of genes with Readthrough : 6962
  - Plots
  - Done
  
  Rscript --vanilla ./src/DEG_RT.R -d "./results/kallisto/siGL2/" -o "./results/siGL2/" -t 6 -f 4
  - Formatting input files
  - DEG analysis
  converting counts to integer mode
  estimating size factors
  estimating dispersions
  gene-wise dispersion estimates
  mean-dispersion relationship
  final dispersion estimates
  fitting model and testing
  
  
  |Log2FoldChange| Threshold > 4
  Number of genes with Readthrough : 7395
  - Plots
  - Done
  
  
  ```
  
  ## Step 6  
  
  Differential expression between RTs of a condition (e.g., siDDX) vs. Ctrl (e.g., siGL2) 
  
  ```
  Rscript --vanilla -e "source('./bin/DEG_2cond.R')" --help
  Usage: %prog [options]
  
  
  Options:
    -a CHARACTER, --cond1=CHARACTER
  csv file with raw counts for the condition 1
  
  -b CHARACTER, --cond2=CHARACTER
  csv file with raw counts for the condition 2 (control condition)
  
  -o CHARACTER, --out=CHARACTER
  output repertory [default= ./]
  
  -f NUMBER, --lfch=NUMBER
  log2FoldChange Threshold [default= 0.4]
  
  -c CHARACTER, --coordFile=CHARACTER
  xlsx GenesAndRT_infos file
  
  -h, --help
  Show this help message and exit
  
  ```
  
  Example : 
    
    
    ```
  Rscript --vanilla ./src/DEG_2cond.R -a "./results/siDDX/rawcounts.csv" -b "./results/siGL2/rawcounts.csv" -o "./results/siDDX-vs-siGL2/" -f 0.4 -c "./results/GenesAndRT_infos_10000bases_20250925.xlsx"
  - Formatting input files
  - DEG analysis
  estimating size factors
  estimating dispersions
  gene-wise dispersion estimates
  mean-dispersion relationship
  final dispersion estimates
  fitting model and testing
  
  
  |Log2FoldChange| Threshold > 0.4
  Number of genes with Readthrough : 1139
  - Plots
  - Final Excel File
  - Done
  
  ``` 
  
  ### Step 7 
  
  Generation of differential RT visualization for each significant element. 
  
  ```
  Rscript --vanilla ./bin/pseudoCounts.R --help 
  Usage: ./bin/pseudoCounts.R [options]
  
  
  Options:
    -p CHARACTER, --path_infos=CHARACTER
  xlsx files output `DEG_2cond.R`
  
  -a CHARACTER, --cond1=CHARACTER
  condition 1 repertory
  
  -b CHARACTER, --cond2=CHARACTER
  condition 2 repertory 
  
  -w CHARACTER, --bwpath=CHARACTER
  pseudobam kallisto results directories.
  
  -B INTEGER, --binsize=INTEGER
  bin size Threshold [default= 50]
  
  -m INTEGER, --thresholdmean=INTEGER
  minimum average value of counts on the bin (B). If (n) bins are below the value, then there is no more RT. [default= 2]
  
  -n INTEGER, --nconsecutive=INTEGER
  Number of bins to check with the minimum mean expression value. [default= 2]
  
  -o CHARACTER, --out=CHARACTER
  output repertory [default= ./]
  
  -t INTEGER, --threads=INTEGER
  Number of process parallelization [default= 1]
  
  -h, --help
  Show this help message and exit
  
  ``` 
  
  Example 
  
  ``` 
  Rscript --vanilla ./bin/pseudoCounts.R -w "./results/kallisto" -x "./results/DEG/siDDX-vs-siGL2/cond1-vs-cond2_DESeq2_results.xlsx" -a "siDDX" -b "siGL2" -B 50 -m 2 -n 2 -o "./results/" -t 2 
  
  Start : 2025-09-25 11:25:19.209092
  Step 1/3 - Loading BigWig files
  Step 2/3 - Generation of coverage images ( per gene )
  Step 3/3 - Combine PDF files
  Done : 2025-09-25 12:03:16.582203
  
  ``` 
  