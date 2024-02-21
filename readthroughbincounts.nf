#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
========================================================================================================================
                                                Readthrough Bin Counts
========================================================================================================================

ReadthroughBinCounts analysis pipeline :
 * Pipeline dedicated to readthrough analysis.

Maintainer Héléne Polvèche <helene.polveche@ens-lyon.fr>
Maintainer Xavier Grand <xavier.grand@inserm.fr>

Creation date: 04/01/2024 by Xavier Grand

 ****************************************************************
                      Help Message Definition
 ****************************************************************
*/

def helpMessage() {
    log.info"""
    Usage:
    Pipeline dedicated to readthrough analysis of short-reads RNAseq.
    The typical command for running the pipeline is as follows:

      nextflow ./src/readthroughbincounts.nf -c ./src/nextflow.config -profile singularity

    Configuration argument:
      -profile [str]                Configuration profile to use.
                                    Available: docker, singularity, podman, psmn, ccin2p3

    Samples:
      --fastq [path]                Path and Pattern to fastq files.
                                    Single-end: "[PATH]/*.fastq"
                                    Paired-end: "[PATH]/*{1,2}.fastq"
      --bam [path]                  Path to bam files.

    References:
      --fasta [path]                Path to reference genome fasta file.
      --gtf [path]                  Path to the reference geneome gtf annotation file.

    Readthrough parameters:
      --RT [int]                    Size of Readthrough search zone after last gene exon (#bases) [default= 10000].

    Help:                           Display this help message.
      --help
      --h
    
    """.stripIndent()
}

// Show help message

params.help = ""
params.h = ""

if (params.help || params.h) {
    helpMessage()
    exit 0
}

/*
 ****************************************************************
                      Default Parameters
 ****************************************************************
*/

params.fastq = ""
params.bam = ""
params.gtf = ""
params.fasta = ""
params.RT = 10000

params.<truc>_out = "00_truc/"

/*
 ****************************************************************
                              Logs
 ****************************************************************
*/

log.info "Reference genome fasta file: ${params.fasta}"
log.info "Reference genome gtf file: ${params.gtf}"
log.info "Bam files: ${params.bam}"
log.info "Size of Readthrough search zone after last gene exon (#bases): ${params.RT}"

/*
 ****************************************************************
                        Channel definitions
 ****************************************************************
*/

Channel
  .fromPath( params.gtf )
  .ifEmpty { exit 1, "please specify --gtf option (--gtf [Path to gtf file])" }
  .map( it -> [it.baseName, it])
  .set { gtf_file }

Channel
  .fromFilePairs( params.fastq, size: -1 )
  .ifEmpty { error "Cannot find any fastq files matching: ${params.fastq}" }
  .map( it -> [it.baseName, it])
  .set { fastq_files }

Channel
  .fromPath( params.bam )
  .ifEmpty { error "Cannot find any genome files matching: ${params.bam}" }
  .map( it -> [it.baseName, it])
  .set { bam_files }

Channel
  .fromPath( params.fasta )
  .ifEmpty { error "Cannot find any fasta files matching: ${params.fasta}" }
  .map( it -> [it.baseName, it])
  .set { fasta_file }

/*
 ****************************************************************
                          Imports
 ****************************************************************
*/

include { grep_that_shit } from "./nf_modules/readthroughbincounts/main.nf" addParams(grep_that_shit_out: "01_ReferenceFiles/")
include { refToKallisto } from "./nf_modules/readthroughbincounts/main.nf" addParams(grep_that_shit_out: "01_ReferenceFiles/")
include { fasta_from_bed } from "./nf_modules/bedtools/main.nf" addParams(fasta_from_bed_out: "01_ReferenceFiles/")
include { index_fasta } from "./nf_modules/kallisto/main.nf" addParams(index_fasta_out: "01_ReferenceFiles/")
include { mapping_fastq } from "./nf_modules/kallisto/main.nf" addParams(mapping_fastq_out: "02_Kallisto/")

/*
 ****************************************************************
                          Workflow
 ****************************************************************
*/

workflow {

// Step 1 : GTF select 'gene' lines
grep_that_shit(gtf_file)

// Step 2 : bed pour avoir le gene puis le gene + 10000kb
refToKallisto(grep_that_shit.out.genes_gtf)

// Step 3 : création d'un fasta file pour kallisto
fasta_from_bed(fasta_file, refToKallisto_out.bed_file)

// Step 4 : index & quant kallisto (PSMN) v46.2
index_fasta(fasta_file)
mapping_fastq(index_fasta_out.index.collect(), fastq_files)

// Step 5 : Formattage table de comptage et Detection des Readthrough par DESeq2

// Step 5b : Differentiel entre les RT d'une condition (eg siDDX) vs Ctrl (eg siGL2)

// Step 6 : Selection des genes diff sig & comptage des reads / bases

// Step 7 : Bi-segmentation (fin du RT)

// Step 8 : Ratio & formattage final

}