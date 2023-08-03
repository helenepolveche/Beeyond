# ReadthroughBinCounts

Comptage des readthrough dans des fichiers BAM, à partir de coordonnées BED

## Step 1 : GTF select 'gene' lines 

```
grep -P "\tgene\t" Homo_sapiens.GRCh37.75.gtf > Homo_sapiens.GRCh37.75.genes.gtf
```

## Step 2 : bed pour avoir le gene puis le gene + 10kb 

```
gtfConvert()
```


## Step 3 : création d'un fasta file pour kallisto 

```
bedtools getfasta -name -fi ~/[PATH]/genomes/Homo_sapiens.GRCh37.dna.primary_assembly.fa -bed GenesAndRT_10000bases_tete.bed -fo Homo_sapiens.GRCh37.GenesAndRT.fasta
```

## Step 4 : index kallisto (PSMN) v46.2 

```
kallisto index -i GRCh37_GenesAndRT  ../genome/Homo_sapiens.GRCh37.GenesAndRT.fasta
```

## Step 5 : Formattage table de comptage 



## Step 6 : Detection des Readthrough par DESeq2 



## Step 7 : Selection des genes diff sig & comptage des reads / bases 


## Step 8 : Bi-segmentation (fin du RT) 


## Step 9 : Ratio & formattage final 



