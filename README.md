# Beeyond : A Nextflow-based pipeline for detection and differential analysis of transcriptional readthrough.

<p align="center">
  <img src="https://img.shields.io/badge/Nextflow-DSL2-23aa62">
  <img src="https://img.shields.io/badge/Docker-Ready-0db7ed">
  <img src="https://img.shields.io/badge/R-4.4.0-blue">
  <img src="https://img.shields.io/badge/RNAseq-Readthrough-orange">
</p>

<img src="img/beeyond_logo_white.png" alt="beeyond logo" width="150" height="150"> 

<p align="left">
<b>Beeyong</b> is a modular, containerized Nextflow pipeline designed to identify, quantify, and visualize transcriptional reading events from RNA-seq data (short reads, paired-end). It automates the construction of gene + read (RT) regions from a reference (GTF), quantifies expression using kallisto, performs differential expression analysis between canonical exons and RT regions, and generates coverage-based visualizations. The workflow ensures full reproducibility through Docker integration and YAML-based configuration. 
</p> 

<img src="img/NCKAP5L_DDX-vs-siGL2_GRCh38.png" alt="NCKAP5L_example"> 

<p>
Before running Beeyong, install Nextflow, Docker, and download the required reference genome and annotation files. 
The following steps assume a Unix-like environment (Linux or macOS).  A minimum of 32 GB of RAM is required. 
Typical runtime is 2–3 hours depending on input size and available resources. 
</p>

1° Install Nextflow : Installation instructions and system requirements are available on the official Nextflow website: https://www.nextflow.io/docs/latest/getstarted.html
After installation, verify that Nextflow is available in your environment by running:
nextflow -version

2° Install Docker following the official documentation for your operating system: https://docs.docker.com/get-docker/ 

Verify Docker installation with :

docker run hello-world 

Once Docker is installed, download the three required images used by the pipeline modules ( https://hub.docker.com/u/polvechehelene ) :

```
docker pull polvechehelene/r_processes:latest
docker pull polvechehelene/bedtools_bwtools:latest
docker pull polvechehelene/kallisto_quant:latest
```

These containers respectively include:
    • r_processes:latest : all R-based modules (annotation, DEG, and image generation)
    • bedtools_bwtools:latest : BEDTools and bedGraphToBigWig utilities
    • kallisto_quant:latest : tools for pseudoalignment and quantification

Confirm successful installation with:
docker images

3° Clone the repository Github, Beeyond  
The Beeyond pipeline is hosted on GitHub at: https://github.com/helenepolveche/Beeyond

git clone https://github.com/helenepolveche/Beeyond.git 

This will create a local directory named Beeyond/ containing all pipeline files, including: 

Beeyond/
├── Beeyond.nf
├── modules/
├── docker/
├── img/
├── bin/
├── params_config.yaml
├── nextflow.config
├── LICENSE
├── README.md

Create a ‘data’ folder to copy your references and fastq files. 

4° Download genome annotation and reference FASTA
Obtain both the GTF annotation and the FASTA reference genome required by Beeyong for readthrough region generation and quantification.
Example using Homo sapiens GRCh38 (Ensembl release 99):
wget ftp://ftp.ensembl.org/pub/release-99/gtf/homo_sapiens/Homo_sapiens.GRCh38.99.gtf.gz
wget ftp://ftp.ensembl.org/pub/release-99/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
gunzip Homo_sapiens.GRCh38.99.gtf.gz
gunzip Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz

5° Copy your fastq files to the `data` folder. Files from the same condition must have a common prefix (e.g.: siDDX). Paired-end files must have the suffixes R1, R2 (followed by the compressed format extension ‘.fastq.gz’). 

6° Configuration file setup (`params_config.yaml`)
Beeyond uses a YAML configuration file named params_config.yaml to define all input paths, computational resources, and analysis parameters.
This file allows the workflow to run reproducibly and independently of hard-coded paths.

#### Global Resources  

| Parameter   | Description                              |
|-------------|------------------------------------------|
| `outdir`    | General output directory                 |
| `cpus`      | Number of CPUs per process               |
| `memory`    | Max memory per process (e.g. `"28 GB"`)  |
| `time`      | Max execution time per process (e.g. `"12h"`) | 

--- 

#### Main inputs  

| Parameter     | Description                                                                 |
|---------------|-----------------------------------------------------------------------------|
| `gtf`         | GTF annotation file (Ensembl / GENCODE format)                              |
| `fasta_ref`   | Reference genome FASTA file                                                 |

---

#### REF_TO_KALLISTO`  

| Parameter            | Description                                                                 |
|----------------------|-----------------------------------------------------------------------------|
| `suffix`             | Suffix used in output filenames                                             |
| `rt_kb`              | Length (bp) of readthrough (RT) regions downstream of last exon             |
| `chr_list`           | Comma-separated list of chromosomes to include                              |
| `min_exons`          | Minimum number of exons per gene                                            |
| `min_last_exon_bp`   | Minimum size (bp) of the last exon                                          |
| `threads`            | Number of threads used by the R script                                      |

---

#### BEDTOOLS_GETFASTA`

| Parameter             | Description                                                   |
|-----------------------|---------------------------------------------------------------|
| `fasta_output_name`   | Output FASTA filename for gene + RT combined regions          |

---

#### KALLISTO_INDEX`

| Parameter             | Description                                                   |
|-----------------------|---------------------------------------------------------------|
| `index_name`          | Name of the kallisto index                                    |
| `kallisto_index_dir`  | Directory for storing the `.idx` index file                   |
| `kmer`                | k-mer size for kallisto indexing                              |

---

#### KALLISTO_QUANT`, `SAMTOOLS_SORT_INDEX` & `BAM_TO_BIGWIG`  

| Parameter         | Description                                                                 |
|-------------------|-----------------------------------------------------------------------------|
| `outdir_kallisto` | Output directory for kallisto quantifications                               |
| `fastq_glob`      | Glob pattern to locate input FASTQ files                                    |

---

#### DEG_RT` (Readthrough vs Canonical Exon)

| Parameter             | Description                                                   |
|-----------------------|---------------------------------------------------------------|
| `deg_cond1_name`      | Name of condition 1 (e.g. `siDDX`)                            |
| `deg_cond1_prefix`    | Sample prefix for cond1 (used to match kallisto output dirs)  |
| `deg_cond2_name`      | Name of condition 2 (e.g. `siGL2`)                            |
| `deg_cond2_prefix`    | Sample prefix for cond2                                       |
| `deg_lfch`            | log2FoldChange cutoff for significance                        |
| `deg_outdir_base`     | Output directory for DEG results                              |

---

#### DEG_2COND` (Between-condition RT comparison)

| Parameter  | Description                                                        |
|------------|--------------------------------------------------------------------|
| `lfch`     | log2FoldChange threshold for differential expression between cond1 and cond2 |

---

#### COV_IMG` (Coverage Plots)

| Parameter         | Description                                                         |
|-------------------|---------------------------------------------------------------------|
| `threads_img`     | Number of threads used for image generation (adjust to BAM size, Highly resource-intensive (RAM))    |
| `binSize`         | Bin size in base pairs                                              |
| `threshold_min`   | Minimum signal threshold for a bin to be considered expressed       |
| `n_consecutive`   | Minimum number of consecutive bins above threshold to define a peak |

---

7° Run the Beeyond workflow 
Execute the following command in a terminal from the pipeline directory:

```
nextflow run . -main-script ./Beeyond.nf \
  -profile docker \
  -params-file params_config.yaml \
  -resume
```

Check the terminal output for the message:
```
Workflow finished: all processes executed successfully. 
```

Example : 

```
nextflow run . -main-script ./readthroughBC.nf -profile docker -params-file params_config.yaml -with-report -resume -with-timeline -with-dag dag.html

 N E X T F L O W   ~  version 25.04.6

Launching `./readthroughBC.nf` [magical_boltzmann] DSL2 - revision: bbea702c5f

executor >  local (26)
[de/0fe2ea] REF_TO_KALLISTO (Homo_sapiens.GRCh38.99)                                 [100%] 1 of 1 ✔
[ab/1e1633] BEDTOOLS_GETFASTA (GenesAndRT_10000bases_readthrough_GRCh38.99_20250930) [100%] 1 of 1 ✔
[64/c5645c] SAMTOOLS_FAIDX (Homo_sapiens.GRCh38.99.GenesAndRT)                       [100%] 1 of 1 ✔
[9c/9c5a98] KALLISTO_INDEX (Homo_sapiens.GRCh38.99.GenesAndRT)                       [100%] 1 of 1 ✔
[e9/a811a7] KALLISTO_QUANT_PSEUDOBAM (5Y_siDDX5-17_B1)                               [100%] 6 of 6 ✔
[29/96a6af] SAMTOOLS_SORT_INDEX (5Y_siDDX5-17_B1)                                    [100%] 6 of 6 ✔
[10/ee2656] BAM_TO_BIGWIG (5Y_siDDX5-17_B1)                                          [100%] 6 of 6 ✔
[97/71ae05] DEG_RT (siDDX)                                                           [100%] 2 of 2 ✔
[94/15159a] DEG_2COND (siDDX-vs-siGL2)                                               [100%] 1 of 1 ✔
[0c/42b1b0] COV_IMG (Images generation)                                              [100%] 1 of 1 ✔
Workflow finished: all processes executed successfully
Completed at: 30-Sep-2025 18:49:15
Duration    : 2h 23m 31s
CPU hours   : 6.6
Succeeded   : 26

```
 
## Output files  
 
 
├── 📄 Genes_10000bases_readthrough_suffix.bed  
│    BED coordinates of selected genes **without** RT extension  
│     (filtered biotypes: *protein_coding*, *pseudogene*, *lincRNA*, *lncRNA*, *processed_transcript*)     
│     
├── 📄 GenesAndRT_10000bases_readthrough_suffix.bed    
│    BED coordinates of genes **with readthrough regions**,  
│     corrected for strand direction and overlaps with downstream genes     
│    
├── 📄 GenesAndRT_infos_10000bases_readthrough_suffix.xlsx    
│    Excel file with combined gene + RT regions and  
│     region lengths (e.g., exon size, RT size, total region)      
│     

| chrom	| start | end |	symbol |	score |	strand | size | 
| :-------: | :-------: | :-------: | :-----------------------------: | :-------: | :-------: | :-------: | 
| 1 | 4362 | 14829 | WASH7P_ENSG00000227232_RT | 0 | - | 10467 | 
| 1 | 13660 | 24409 | DDX11L1_ENSG00000223972_RT | 0 | + | 10749 | 
| 1 | 29806 | 35174 | FAM138A_ENSG00000237613_RT | 0 | - | 5368 | 
| 1 | 30975 | 41109 | MIR1302-10_ENSG00000243485_RT | 0 | + | 10134 | 
| 1 | 54829 | 62947 | OR4G4P_ENSG00000268020_RT | 0 | + | 8118 | 

  
├── 📄 genome.chrom.sizes_readthrough_suffix.csv    
│    Two-column TSV file (name, size) indicating the length of each corrected     
│     gene/RT region. Required for graph generation (pseudobam).   
│    

| name	| size | 
| :-------: | :-------: | 
| WASH7P_ENSG00000227232_RT	| 10467 | 
| DDX11L1_ENSG00000223972_RT | 10749 | 
| FAM138A_ENSG00000237613_RT | 5368 | 
| MIR1302-10_ENSG00000243485_RT | 10134 | 
| OR4G4P_ENSG00000268020_RT | 8118 | 

├── 📄 LastExons_10000bases_readthrough_suffix.bed  
│    BED coordinates of the last exons of each selected gene, according to filters      
│     (e.g. number of exons, minimum size)      
│     
├── 📄 RT_10000bases_readthrough_suffix.bed  
│    BED coordinates of raw readthrough (RT) regions, defined as the *n* bases  
│     downstream of the last exon   
│    
├── 📄 RT-Only_correctedStartGenes_10000bases_readthrough_suffix.bed  
│    BED of readthrough regions only, corrected to avoid overlaps   
│     with downstream genes and  adjusted start position based on strand direction      
│       
├── 📄 File.fasta  
│    Fasta file used as reference for Kallisto  
│    
├── 📄 File.fasta.fai  
│    FASTA index generated with `samtools faidx`  
│    
├── 📁 kallisto_idx/  
│    Directory containing the kallisto index for quantification  
│    
├── 📁 kallisto/  
│    Output directory with kallisto quantification results  
│     and pseudo-alignments (e.g., abundance.tsv, bam & bw files)  
│    
📁 DEG/     
├── 📁 cond1/     
│   ├── 📄 coldata.csv  
│   │    Design file required for DESeq2 operation  
│   ├── 📄 DEG_plots.pdf  
│   │    Graphs resulting from the differential analysis of RTs  
│   ├── 📄 normcounts.csv  
│   │    Normalized counts file  
│   ├── 📄 RT-vs-Canonicall_all_genes.csv  
│   │    Expression difference (last exon vs RT) for all genes  
│   ├── 📄 RT-vs-Canonical_sig_logFC4_padj005_BM20.csv  
│   │    Significant expression differences (log2FC > 4, padj < 0.05, BM ≥ 20)  
│   ├── 📄 cond1_rawcounts.csv  
│   │    Raw counts file  
│
├── 📁 cond2/  
│    
📁 coverage_img/ 
├── 📄 coverage_plots.pdf  
│    PDF file containing all readthrough events detected as significant by the tool  
│    
├── 📁 cond1-vs-cond2/    
│   ├── 📄 rawcounts.csv   
│   │    Raw counts file  
│   ├── 📄 normcounts.csv  
│   │    Normalized counts file   
│   ├── 📄 cond1-vs-cond2_DESeq2_results.xlsx    
│   │    Differential expression between condition 1 and condition 2 (2 sheets)     
│   │    

| Column name                      | Description                                                                            |
|----------------------------------|----------------------------------------------------------------------------------------|
| `ID`                             | Gene identifier (e.g., symbol + Ensembl gene ID)                                      |
| `baseMean`                       | Mean normalized count across all samples (computed by DESeq2). Reflects global expression level of the gene.               |
| `log2FoldChange`                | Interaction from DESeq2 for (cond1_RT − cond1_exon) − (cond2_RT − cond2_exon). Indicates differential readthrough between conditions.                          |
| `lfcSE`                          | Standard error of the log2FoldChange                                                  |
| `stat`                           | Wald test statistic corresponding to the log2 fold-change.                                 |
| `pvalue`                         | Raw p-value from differential expression test                                         |
| `padj`                           | Adjusted p-value (FDR correction, Benjamini-Hochberg)                           |
| `[sample_cond1]_B[x]` (etc.)     | Raw count for gene ID in sample cond1 – RT signal – (one column by replicate).                        |
| `[sample_cond2]_B[x]` (etc.)         | Raw count for gene ID in sample cond1 – RT signal – (one column by replicate).                        |
| `[sample_cond1]_B[x]_RT` (etc.)     | Raw count for gene ID in sample cond1 – exon – (one column by replicate).                        |
| `[sample_cond2]_B[x]_RT` (etc.)         | Raw count for gene ID in sample cond1 – exon – (one column by replicate).                        |
| `mean_cond1_exon`	| Mean exon expression across all cond1 replicates.  |  
| `mean_cond1_RT`	| Mean readthrough (RT) counts across cond1 replicates.  |  
| `mean_cond2_exon` |	Mean exon expression across cond2 replicates.  |  
| `mean_cond2_RT` |	Mean RT counts across cond2 replicates.  |  
| `ratio_cond1` |	Readthrough ratio in cond1: 100 × (mean_cond1_RT / mean_cond1_exon). Expressed as relative RT activity.  |  
| `ratio_cond2` |	Readthrough ratio in cond2: 100 × (mean_cond2_RT / mean_cond2_exon).  |  
| `diff_ratio` |	Difference in RT ratios between conditions: (ratio_cond1 − ratio_cond2). Positive = higher RT in cond1; negative = lower RT in cond1.
| `strand`                         | Gene strand orientation (`+` or `-`)                                                  |
| `chrom`                          | Chromosome                                                                            |
| `start_exon`                     | Start position of the last exon                                                       |
| `end_exon`                       | End position of the last exon                                                         |
| `size_exon`                      | Size of the last exon (in base pairs)                                                 |
| `start_RT`                       | Start position of the readthrough region                                              |
| `end_RT`                         | End position of the readthrough region                                                |
| `size_RT`                        | Size of the readthrough region (in base pairs)                                        |





Examples created using the dataset provided in the publication :    
Terrone S, Valat J, Fontrodona N, Giraud G et al. <b>RNA helicase-dependent gene looping impacts messenger RNA processing</b>.    
<i>Nucleic Acids Res</i> 2022 Sep 9;50(16):9226-9246. PMID: [36039747](https://pmc.ncbi.nlm.nih.gov/articles/PMC9458439/)  

[GSE183205](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE183205) 



## Results 

![Terrone et al, 2022](img/Terrone2022_fig1B.png)

  
The markers validated in <i>Terrone et al, 2022</i> (Figure 1B) are found to be significant : 
- NCS1 
- PPARD 
- RAB36 
- NCKAP5L
- FBLN1 

The SH3TC1 gene does not have significantly variable RT between siDDX and siGL2. 
 - p-adj = 0,2360 et p-val = 0,01734, 
 - log2FC = 1.61, 
 - BM = 58.15   
 
    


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


 
 



