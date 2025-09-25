# ReadthroughBinCounts

Comptage des readthrough dans des fichiers BAM, à partir de coordonnées BED

## Step 1 : bed pour avoir le dernier exon puis l'exon + 10kb 

Packages : 
- tidyverse 
- progress 
- GenomicRanges 
- valr 
- rtracklayer 
- GenomicFeatures
- optparse 
- foFuture 
- DESeq2 
- viridis 
- gplots 
- openxlsx
- progressr 
- furrr 

Outils : 
- R 
- bedtools
- kallisto
- bedGraphToBigWig


```
Rscript --vanilla -e "source('./src/refToKallisto.R')" --help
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
                List of chromosomes you want to keep (default: humain chr) [default= 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,X,Y,MT]

        -t THREADS, --threads=THREADS
                Number of process parallelization [default= 1]

        -h, --help
                Show this help message and exit


Rscript --vanilla -e "source('./src/refToKallisto.R')" -f "./data/Homo_sapiens.GRCh37.75.gtf" -o "./results/" -s "20240829_bis" -t 6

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
2023-07 : 
 - /!\ faire sur le dernier exon et non tout le gène, reprendre data Xavier 
 - Version - last exon ( All bases )  
 
2024-02-18 : 
 - On commence à partir d'un GTF entier ( suppression de la 1ère étape `grep`) 
 - Changement gène to last Exon 
 - Temps relativement long ~7 minutes pour recherche du last Exon
 - Selection des gènes qui ont au moins X exons ( defaut : 4) 
 - Taille du dernier exons ? Mettons une limite ? 
 - Taille minimal du RT ? Mettons une limite ? 
 - Pour GRCh37.75 --> 17593 gènes codant des proteines et avec au moins 4 exons 
 
2024-03-04 : 
 - Genes aussi non codant
 - defaut du nombre d'exons par gene = 1 
 - Petits exons : Calculer nombre de last exons qui ont une taille inf à X
 - Afficher taille du dernier exons dans fichier resultat
 - Parametre à inclure avec NUMBER par defaut (taille last exon)
 - Afficher taille du RT dans fichier resultat, mais pas de taille minimale pour le moment
 - COmparatif Genes vs Exons

 2024-08-28 : 
 
 `refToKallisto.R` : 
  - Nombre minimal d'exons par gene = 1 : Fait 
  - Genes aussi non codant. Biotypes selectionnés : protein_coding", "pseudogene", "lncRNA", "processed_transcript"  
  ( <u>Processed transcript:</u> Gene/transcript that doesn't contain an open reading frame (ORF) 
    <u>Protein coding:</u> Gene/transcipt that contains an open reading frame (ORF). 
    <u>Pseudogene:</u> A gene that has homology to known protein-coding genes but contain a frameshift and/or stop codon(s) which disrupts the ORF. Thought to have arisen through duplication followed by loss of function.  
    <u>Long non-coding RNA (lncRNA):</u> A non-coding gene/transcript >200bp in length 
  )
  - Optimisation du code avec parallelisation sur l'étape "finding last Exon": Passage de 25 minutes à 5 minutes ( 6 threads ) 
  - Ajout de l'info taille du dernier exon, avec filtre sur la taille minimal (option -l) 
  
  Fichiers de résultats pour la suite des opérations : 
  - GenesAndRT_*10000bases_20240828_tests.bed 
  - GenesAndRT_*.xslx ( avec la taille des séquences )


| chrom	| start | end |	symbol |	score |	strand | size | 
| :-------: | :-------: | :-------: | :-----------------------------: | :-------: | :-------: | :-------: | 
| 1 | 4362 | 14829 | WASH7P_ENSG00000227232_RT | 0 | - | 10467 | 
| 1 | 13660 | 24409 | DDX11L1_ENSG00000223972_RT | 0 | + | 10749 | 
| 1 | 29806 | 35174 | FAM138A_ENSG00000237613_RT | 0 | - | 5368 | 
| 1 | 30975 | 41109 | MIR1302-10_ENSG00000243485_RT | 0 | + | 10134 | 
| 1 | 54829 | 62947 | OR4G4P_ENSG00000268020_RT | 0 | + | 8118 | 



## Step 2 : création d'un fasta file pour kallisto 

```
bedtools getfasta -nameOnly -fi ~/[PATH]/genomes/Homo_sapiens.GRCh37.dna.primary_assembly.fa -bed ./results/GenesAndRT_10000bases_20240221.bed -fo ./results/Homo_sapiens.GRCh37.GenesAndRT.fasta

```

## Step 3 a: index & quant kallisto (PSMN) v48.0

```
module use /applis/PSMN/debian11/Lake/modules/all
module load kallisto/0.48.0-gompi-2021b

kallisto index -i ./kallisto_idx/GRCh37_GenesAndRT  ./genome/Homo_sapiens.GRCh37.GenesAndRT.fasta

kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 32 -o kallisto/5Y_siDDX5-17_B1 fastq/5Y_siDDX5-17_B1_R1_cutadapt_match.fastq.gz fastq/5Y_siDDX5-17_B1_R2_cutadapt_match.fastq.gz

kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 32 -o kallisto/5Y_siDDX5-17_B2 fastq/5Y_siDDX5-17_B2_R1_cutadapt_match.fastq.gz fastq/5Y_siDDX5-17_B2_R2_cutadapt_match.fastq.gz

kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 32 -o kallisto/5Y_siDDX5-17_B3 fastq/5Y_siDDX5-17_B3_R1_cutadapt_match.fastq.gz fastq/5Y_siDDX5-17_B3_R2_cutadapt_match.fastq.gz


kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 32 -o kallisto/5Y_siGL2_B1 fastq/5Y_siGL2_B1_R1_cutadapt_match.fastq.gz fastq/5Y_siGL2_B1_R2_cutadapt_match.fastq.gz

kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 32 -o kallisto/5Y_siGL2_B2 fastq/5Y_siGL2_B2_R1_cutadapt_match.fastq.gz fastq/5Y_siGL2_B2_R2_cutadapt_match.fastq.gz

kallisto quant -i kallisto_idx/GRCh37_GenesAndRT -t 32 -o kallisto/5Y_siGL2_B3 fastq/5Y_siGL2_B3_R1_cutadapt_match.fastq.gz fastq/5Y_siGL2_B3_R2_cutadapt_match.fastq.gz

```

## Step 3b: index & quant kallisto (local) v0.46.2

```

kallisto index -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 ./results/Homo_sapiens.GRCh37.GenesAndRT.20240829.fasta

kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -t 8 -o ./data/data20240829/kallisto/5Y_siDDX5-17_B1 ./data/fastq/5Y_siDDX5-17_B1_R1_cutadapt_match.fastq.gz ./data/fastq/5Y_siDDX5-17_B1_R2_cutadapt_match.fastq.gz

kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -t 8 -o ./data/data20240829/kallisto/5Y_siDDX5-17_B2 ./data/fastq/5Y_siDDX5-17_B2_R1_cutadapt_match.fastq.gz ./data/fastq/5Y_siDDX5-17_B2_R2_cutadapt_match.fastq.gz

kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -t 8 -o ./data/data20240829/kallisto/5Y_siDDX5-17_B3 ./data/fastq/5Y_siDDX5-17_B3_R1_cutadapt_match.fastq.gz ./data/fastq/5Y_siDDX5-17_B3_R2_cutadapt_match.fastq.gz


kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -t 8 -o ./data/data20240829/kallisto/5Y_siGL2_B1 ./data/fastq/5Y_siGL2_B1_R1_cutadapt_match.fastq.gz ./data/fastq/5Y_siGL2_B1_R2_cutadapt_match.fastq.gz

kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -t 8 -o ./data/data20240829/kallisto/5Y_siGL2_B2 ./data/fastq/5Y_siGL2_B2_R1_cutadapt_match.fastq.gz ./data/fastq/5Y_siGL2_B2_R2_cutadapt_match.fastq.gz

kallisto quant -i ./data/data20240829/kallisto_idx/GRCh37_GenesAndRT_202408 -t 8 -o ./data/data20240829/kallisto/5Y_siGL2_B3 ./data/fastq/5Y_siGL2_B3_R1_cutadapt_match.fastq.gz ./data/fastq/5Y_siGL2_B3_R2_cutadapt_match.fastq.gz

```

## Step 4 : Formattage table de comptage et Detection des Readthrough par DESeq2

```
Rscript --vanilla ./src/DEG_RT.R --help 
Usage: ./src/DEG_RT.R [options]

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


Rscript --vanilla ./src/DEG_RT.R -d "./data/data20240829/kallisto/siDDX/" -o "./results/siDDX/" -t 6 -f 4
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
 
Rscript --vanilla ./src/DEG_RT.R -d "./data/data20240829/kallisto/siGL2/" -o "./results/siGL2/" -t 6 -f 4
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

## Step 4b : Differentiel entre les RT d'une condition (eg siDDX) vs Ctrl (eg siGL2) 


```
Rscript --vanilla ./src/DEG_2cond.R --help 
Usage: ./src/DEG_2cond.R [options]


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

Rscript --vanilla ./src/DEG_2cond.R -a "./results/siDDX/rawcounts.csv" -b "./results/siGL2/rawcounts.csv" -o "./results/siDDX-vs-siGL2/" -f 0.4 -c "./results/GenesAndRT_infos_10000bases_20240829_bis.xlsx"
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

MAJ : 2024-08-30 

N.B : On retrouve significatifs les marqueurs validés dans [Terrone et al, 2022](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9458439/), Figure 1B : 
- NCS1 
- PPARD 
- RAB36 
- NCKAP5L
- FBLN1 

Le gène SH3TC1 n'a pas de RT significativement variable entre siDDX vs siGL2 : 
 - p-adj = 0,2360 et p-val = 0,01734, 
 - log2FC = 1.61, 
 - BM = 58.15 
 

/!\ créer un argument pour ajouter un coldata (meme si valeur pa defaut)  
/!\ sortie finale avec colonnes moyenne d'expression du last exon sans RT ( basemean pour chaque condition, dc 2 colonnes )  
/!\ sortie finale avec colonnes moyenne d'expression ( basemean pour chaque condition, dc 2 colonnes ) du gene total sans RT (mais pas dans l'analyse stat)  


2024-08-30 : 

- Checker R version > 4.4 : ok (2024-10-07)
- Correction excel file bug format GeneAndRT_infos : OK (2024-10-07) 
- Ajout des coordonnées et tailles des last exon + RT : OK 
- 2 colonnes basmean last Exon seul : en cours (DEG_2cond.R 2024-10-07) 


2024-10-07 : 

--> Plan d'action 

a/ entre borne 0 et taille RT max : ok fait 
b1/ Sous-selection des évenements significatifs pour faire un alignement bam de ces régions génomiques 
b2/ alignement BTW? pseudobam kallisto ? essayer sans sous selection et avec sous selection 
c/ bi seg? 

pseudoCounts.R

2025-08-11 : 

- module nf pour refToKallisto.R : ref_to_kallisto.nf 
- Mise en place du Dockerfile, main.nf, nextflow.config et params_config.yaml 
- 1ers tests de la briques 

```
nextflow info
Version: 25.04.6 build 5954
Created: 01-07-2025 11:27 UTC (13:27 CEST)
System: Linux 6.14.0-27-generic
Runtime: Groovy 4.0.26 on OpenJDK 64-Bit Server VM 21.0.8+9-Ubuntu-0ubuntu124.04.1
Encoding: UTF-8 (UTF-8)
``` 

## Step 0 : construction des images 

```
# kallisto 0.48 + samtools  

docker build -f kallistoQuant_0-48_samtools.Dockerfile -t kallisto-samtools:0.48.0 .
docker run --rm -it kallisto-samtools:0.48.0 kallisto version
docker run --rm -it kallisto-samtools:0.48.0 samtools --version

# bedtools / bedgraph 

docker build -f ./docker/bedtools_bedGraph.Dockerfile -t bedtools-ucsc:2.31.1 .
docker run --rm bedtools-ucsc:2.31.1 bedtools --version
docker run --rm bedtools-ucsc:2.31.1 bedGraphToBigWig 2>&1 | head

# R processes ( ref_to_kallisto & DEG ) 
docker build -f docker/r_processes.Dockerfile -t r_processes:1.0 .
docker run --rm  r_processes:1.0 R -q -e 'sessionInfo()'

```


## Step 1 : ref_to_kallisto.nf 

```
nextflow run . -profile docker -params-file params_config.yaml -with-report -with-trace -resume
```

```
 N E X T F L O W   ~  version 25.04.6

Launching `./main.nf` [infallible_salas] DSL2 - revision: 8ffc68d07a

executor >  local (1)
[f4/2c28e3] process > REF_TO_KALLISTO (Homo_sapiens.GRCh37.75) [100%] 1 of 1 ✔
Completed at: 11-Aug-2025 10:39:28
Duration    : 4m 25s
CPU hours   : 0.4
Succeeded   : 1
```

**Ouptut :**

- _Genes_10000bases_readthrough_20250811.bed_  
Coordonnées BED des gènes retenus (biotypes filtrés : "_protein_coding_", "_pseudogene_", "_lincRNA_", "_lncRNA_", processed_transcript")  
après sélection, sans extensions de readthrough. 

- _GenesAndRT_10000bases_readthrough_20250811.bed_  
Coordonnées combinées des gènes et de leurs régions de readthrough (RT) ajustées après corrections de chevauchement et de sens de brin. 

- _GenesAndRT_infos_10000bases_readthrough_20250811.xlsx_  
Tableau Excel contenant les gènes et RT combinés avec, en plus, la taille (bp) de chaque région. 


| chrom	| start | end |	symbol |	score |	strand | size | 
| :-------: | :-------: | :-------: | :-----------------------------: | :-------: | :-------: | :-------: | 
| 1 | 4362 | 14829 | WASH7P_ENSG00000227232_RT | 0 | - | 10467 | 
| 1 | 13660 | 24409 | DDX11L1_ENSG00000223972_RT | 0 | + | 10749 | 
| 1 | 29806 | 35174 | FAM138A_ENSG00000237613_RT | 0 | - | 5368 | 
| 1 | 30975 | 41109 | MIR1302-10_ENSG00000243485_RT | 0 | + | 10134 | 
| 1 | 54829 | 62947 | OR4G4P_ENSG00000268020_RT | 0 | + | 8118 | 

  
- _genome.chrom.sizes_readthrough_20250811.csv_  
Fichier TSV à deux colonnes (nom, taille) indiquant la longueur de chaque région gène/RT corrigée. Necessaire pour la generation de graphes (pseudobam).

| WASH7P_ENSG00000227232_RT	| 10467 |
| DDX11L1_ENSG00000223972_RT | 10749 |
| FAM138A_ENSG00000237613_RT | 5368 |
| MIR1302-10_ENSG00000243485_RT | 10134 |
| OR4G4P_ENSG00000268020_RT | 8118 |


- _LastExons_10000bases_readthrough_20250811.bed_   
Coordonnées BED des derniers exons de chaque gène retenu, selon les filtres (nombre d’exons, taille minimale). 

- _RT_10000bases_readthrough_20250811.bed_   
Coordonnées BED des régions de readthrough brutes, définies comme les n bases après le dernier exon de chaque gène. 

- _RT-Only_correctedStartGenes_10000bases_readthrough_20250811.bed_   
Coordonnées BED des RT seules, après corrections pour éviter chevauchements avec gènes suivants et ajustement de la position de départ selon le brin. 

## Step 2 : bedtools_getfasta.nf ( +step1)

```
nextflow run . -main-script ./readthroughBC.nf -profile docker -params-file params_config.yaml -with-report
```

```
 N E X T F L O W   ~  version 25.04.6

Launching `./readthroughBC.nf` [mad_boyd] DSL2 - revision: 2bb9dc757f

executor >  local (2)
[b6/3e35a8] process > REF_TO_KALLISTO (Homo_sapiens.GRCh37.87)                                 [100%] 1 of 1 ✔
[86/64de0a] process > BEDTOOLS_GETFASTA (GenesAndRT_10000bases_readthrough_GRCh37.87_20250811) [100%] 1 of 1 ✔
Completed at: 11-Aug-2025 11:22:08
Duration    : 4m 14s
CPU hours   : 0.3
Succeeded   : 2

```

**Ouptut :** 

- _Homo_sapiens.GRCh37.87.GenesAndRT.fasta_  
Fichier FASTA permettant de quantiffier les exons et RT+exons avec l'outil Kallisto


## Step 3 : kallisto (index + quant + sort) (+ steps1/2) 

Automatisation de la génération des pseudobam -> BAM sorted/ index -> BW, nécessaires à la génération d'images 

```
nextflow run . -main-script ./readthroughBC.nf -profile docker -params-file params_config.yaml -with-report -resume
``` 

``` 
[31/6a9bf7] REF_TO_KALLISTO (Homo_sapiens.GRCh37.87)                                  [100%] 1 of 1, cached: 1 ✔
[55/0d7b94] BEDTOOLS_GETFASTA (GenesAndRT_10000bases_readthrough_GRCh37.87_20250811b) [100%] 1 of 1, cached: 1 ✔
[c6/3a2400] SAMTOOLS_FAIDX (Homo_sapiens.GRCh37.87.GenesAndRT)                        [100%] 1 of 1, cached: 1 ✔
[37/dff244] KALLISTO_INDEX (Homo_sapiens.GRCh37.87.GenesAndRT)                        [100%] 1 of 1, cached: 1 ✔
[41/9516dd] KALLISTO_QUANT_PSEUDOBAM (5Y_siDDX5-17_B1)                                [100%] 6 of 6, cached: 6 ✔
[cc/ce0c92] SAMTOOLS_SORT_INDEX (5Y_siDDX5-17_B3)                                     [100%] 6 of 6 ✔
[6c/12742e] BAM_TO_BIGWIG (5Y_siGL2_B2)                                               [  0%] 0 of 6

```

# Step 4 : Bam to Bigwig (+ steps1/2/3 )

Automatisation de la génération de bigwig, nécéssaires par la suite pour la visualisation des RT
```
nextflow run . -main-script ./readthroughBC.nf -profile docker -params-file params_config.yaml -with-report -resume
``` 


Tests sur le contener : 
```
docker run --rm -it \
  -v "$PWD":/work -w /work \
  mylab/bedtools-ucsc:2.31.1 \
  bash
``` 

```
nextflow run . -main-script ./readthroughBC.nf -profile docker -params-file params_config.yaml -with-report -resume

 N E X T F L O W   ~  version 25.04.6

Launching `./readthroughBC.nf` [zen_leakey] DSL2 - revision: 05f0bbde7f

WARN: Access to undefined parameter `container` -- Initialise it to a default value eg. `params.container = some_value`
executor >  local (6)
[08/7d8bb9] REF_TO_KALLISTO (Homo_sapiens.GRCh37.87)                                  [100%] 1 of 1, cached: 1 ✔
[ac/43b6e2] BEDTOOLS_GETFASTA (GenesAndRT_10000bases_readthrough_GRCh37.87_20250811b) [100%] 1 of 1, cached: 1 ✔
[db/12425b] SAMTOOLS_FAIDX (Homo_sapiens.GRCh37.87.GenesAndRT)                        [100%] 1 of 1, cached: 1 ✔
[d1/f85767] KALLISTO_INDEX (Homo_sapiens.GRCh37.87.GenesAndRT)                        [100%] 1 of 1, cached: 1 ✔
[45/129e0a] KALLISTO_QUANT_PSEUDOBAM (5Y_siDDX5-17_B3)                                [100%] 6 of 6, cached: 6 ✔
[aa/a7cf1b] SAMTOOLS_SORT_INDEX (5Y_siDDX5-17_B1)                                     [100%] 6 of 6, cached: 6 ✔
[e2/3b8cb2] BAM_TO_BIGWIG (5Y_siGL2_B3)                                               [100%] 6 of 6 ✔

Completed at: 26-Aug-2025 11:35:43
Duration    : 23m 24s
CPU hours   : 6.1 (93,6% cached)
Succeeded   : 6
Cached      : 16
 
```

# Step 5 : counts and DEG in condition (+ steps1/2/3/4 )

Formattage table de comptage et Detection des Readthrough par DESeq2 dans chaque condition. 

```
nextflow run . -main-script ./readthroughBC.nf -profile docker -params-file params_config.yaml -with-report -resume -with-timeline -with-dag dag.html

 N E X T F L O W   ~  version 25.04.6

Launching `./readthroughBC.nf` [trusting_spence] DSL2 - revision: ba02a921af

[bb/c953d0] process > REF_TO_KALLISTO (Homo_sapiens.GRCh37.87)                                 [100%] 1 of 1, cached: 1 ✔
[b4/a60e9a] process > BEDTOOLS_GETFASTA (GenesAndRT_10000bases_readthrough_GRCh37.87_20250901) [100%] 1 of 1, cached: 1 ✔
[69/8b0615] process > SAMTOOLS_FAIDX (Homo_sapiens.GRCh37.87.GenesAndRT)                       [100%] 1 of 1, cached: 1 ✔
[9a/1b20e6] process > KALLISTO_INDEX (Homo_sapiens.GRCh37.87.GenesAndRT)                       [100%] 1 of 1, cached: 1 ✔
[75/28d64e] process > KALLISTO_QUANT_PSEUDOBAM (5Y_siDDX5-17_B1)                               [100%] 6 of 6, cached: 6 ✔
[2b/cc9194] process > SAMTOOLS_SORT_INDEX (5Y_siDDX5-17_B3)                                    [100%] 6 of 6, cached: 6 ✔
[10/13f2bd] process > BAM_TO_BIGWIG (5Y_siDDX5-17_B3)                                          [100%] 6 of 6, cached: 6 ✔
[7f/a6d1ee] process > DEG_RT (siDDX)                                                           [100%] 2 of 2, cached: 2 ✔

Workflow finished: all processes executed successfully                                                        -

``` 

# Step 6 : Differentiel entre les RT d'une condition (eg : cond1 siDDX) vs Ctrl (eg cond2 siGL2) (+ steps1/2/3/4/5 )

```
nextflow run . -main-script ./readthroughBC.nf -profile docker -params-file params_config.yaml -with-report -resume -with-timeline -with-dag dag.html

 N E X T F L O W   ~  version 25.04.6

Launching `./readthroughBC.nf` [sick_lavoisier] DSL2 - revision: 8abbdd5c7d

executor >  local (3)
[bb/c953d0] process > REF_TO_KALLISTO (Homo_sapiens.GRCh37.87)                                 [100%] 1 of 1, cached: 1 ✔
[c8/12a6ae] process > BEDTOOLS_GETFASTA (GenesAndRT_10000bases_readthrough_GRCh37.87_20250901) [100%] 1 of 1, cached: 1 ✔
[ee/6f1c44] process > SAMTOOLS_FAIDX (Homo_sapiens.GRCh37.87.GenesAndRT)                       [100%] 1 of 1, cached: 1 ✔
[32/90eca5] process > KALLISTO_INDEX (Homo_sapiens.GRCh37.87.GenesAndRT)                       [100%] 1 of 1, cached: 1 ✔
[28/16dfb9] process > KALLISTO_QUANT_PSEUDOBAM (5Y_siDDX5-17_B3)                               [100%] 6 of 6, cached: 6 ✔
[ee/ba7c74] process > SAMTOOLS_SORT_INDEX (5Y_siGL2_B1)                                        [100%] 6 of 6, cached: 6 ✔
[d6/b12ab2] process > BAM_TO_BIGWIG (5Y_siDDX5-17_B1)                                          [100%] 6 of 6, cached: 6 ✔
[e2/eee8b0] process > DEG_RT (siGL2)                                                           [100%] 2 of 2 ✔
[33/6771eb] process > DEG_2COND (siDDX-vs-siGL2)                                               [100%] 1 of 1 ✔
Workflow finished: all processes executed successfully
Completed at: 08-Sep-2025 13:40:40
Duration    : 1m 5s
CPU hours   : 5.8 (98,6% cached)
Succeeded   : 3
Cached      : 22

```

# Step 7 : Graphical coverage 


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
                

Rscript --vanilla ./bin/pseudoCounts.R -w "./results/kallisto" -x "./results/DEG/siDDX-vs-siGL2/cond1-vs-cond2_DESeq2_results.xlsx" -a "siDDX" -b "siGL2" -B 50 -m 2 -n 2 -o "./results/" -t 2 

Start : 2025-09-15 11:25:19.209092
Step 1/3 - Loading BigWig files
Step 2/3 - Generation of coverage images ( per gene )
Step 3/3 - Combine PDF files
Done : 2025-09-15 12:03:16.582203

``` 


```
nextflow run . -main-script ./readthroughBC.nf -profile docker -params-file params_config.yaml -with-report -resume -with-timeline -with-dag dag.html
Nextflow 25.04.7 is available - Please consider updating your version to it

 N E X T F L O W   ~  version 25.04.6

Launching `./readthroughBC.nf` [desperate_brazil] DSL2 - revision: e6d1e8a276

executor >  local (4)
[f5/8a618a] REF_TO_KALLISTO (Homo_sapiens.GRCh38.99)                                 [100%] 1 of 1, cached: 1 ✔
[31/3a5f52] BEDTOOLS_GETFASTA (GenesAndRT_10000bases_readthrough_GRCh38.99_20250922) [100%] 1 of 1, cached: 1 ✔
[c4/f8852f] SAMTOOLS_FAIDX (Homo_sapiens.GRCh38.99.GenesAndRT)                       [100%] 1 of 1, cached: 1 ✔
[f6/5ebe85] KALLISTO_INDEX (Homo_sapiens.GRCh38.99.GenesAndRT)                       [100%] 1 of 1, cached: 1 ✔
[15/de15e9] KALLISTO_QUANT_PSEUDOBAM (5Y_siDDX5-17_B1)                               [100%] 6 of 6, cached: 6 ✔
[d5/977166] SAMTOOLS_SORT_INDEX (5Y_siDDX5-17_B2)                                    [100%] 6 of 6, cached: 6 ✔
[19/e1dcc5] BAM_TO_BIGWIG (5Y_siDDX5-17_B3)                                          [100%] 6 of 6, cached: 6 ✔
[45/a4fbb3] DEG_RT (siGL2)                                                           [100%] 2 of 2 ✔
[c1/ec8fb6] DEG_2COND (siDDX-vs-siGL2)                                               [100%] 1 of 1 ✔
[65/e24dcc] COV_IMG (Images generation)                                              [100%] 1 of 1 ✔
Workflow finished: all processes executed successfully
Completed at: 25-Sep-2025 11:42:56
Duration    : 44m 34s
CPU hours   : 6.7 (78% cached)
Succeeded   : 4
Cached      : 22




```

 
** Notes ** : Pour les nouvelles images créées -->  registre public (Docker Hub, Quay.io, GitHub Container Registry…). 
- r_processes:1.0 
- bedtools-ucsc:2.31.1 
- kallisto-samtools:0.48.0 
 

