nextflow.enable.dsl=2

include { REF_TO_KALLISTO }     from './modules/local/ref_to_kallisto.nf'
include { BEDTOOLS_GETFASTA }   from './modules/local/bedtools_getfasta.nf'

// ---- Params & defaults (écrasés par -params-file) ----
params.gtf                 = params.gtf ?: null
params.outdir              = params.outdir ?: 'results'
params.suffix              = params.suffix ?: 'readthrough'
params.rt_kb               = params.rt_kb ?: 10000
params.chr_list            = params.chr_list ?: '1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,X,Y,MT'
params.min_exons           = params.min_exons ?: 1
params.min_last_exon_bp    = params.min_last_exon_bp ?: 1
params.threads             = params.threads ?: 4

params.cpus                = params.cpus ?: 4
params.memory              = params.memory ?: '8 GB'
params.time                = params.time ?: '8h'

params.container           = params.container ?: null                    // image pour ref_to_kallisto
params.container_bedtools  = params.container_bedtools ?: 'quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_2'

// FASTA + nom de sortie pour getfasta
params.fasta_ref           = params.fasta_ref ?: null
params.fasta_output_name   = params.fasta_output_name ?: 'GenesAndRT.fasta'

// ---- Validations ----
if( params.gtf == null || !file(params.gtf).exists() )
  error "GTF not found: ${params.gtf}"
def RSCRIPT_FILE = file("${projectDir}/bin/refToKallisto.R")
if( !RSCRIPT_FILE.exists() )
  error "R script not found at ${RSCRIPT_FILE}"
if( params.fasta_ref == null || !file(params.fasta_ref).exists() )
  error "Reference FASTA not found: ${params.fasta_ref}"

// ---- Channels ----
Channel.fromPath(params.gtf).set { GTF_CH }
Channel.fromPath(params.fasta_ref).set { FASTA_REF_CH }

// ---- Workflow ----
workflow {
  // Step 1: GTF -> BEDs (emit 'genes_and_rt')
  REF_TO_KALLISTO(
    GTF_CH,
    RSCRIPT_FILE,
    params.suffix,
    params.rt_kb as int,
    params.chr_list,
    params.min_exons as int,
    params.min_last_exon_bp as int,
    params.threads as int
  )

  // Step 2: GenesAndRT BED -> FASTA
  BEDTOOLS_GETFASTA(
    FASTA_REF_CH,
    REF_TO_KALLISTO.out.genes_and_rt,
    params.fasta_output_name
  )
}
