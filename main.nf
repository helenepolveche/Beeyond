nextflow.enable.dsl=2

include { REF_TO_KALLISTO } from './modules/local/ref_to_kallisto.nf'

// --------- Defaults (w/o-params-file) ----------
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
params.container           = params.container ?: null

// --------- Validations ----------
if( params.gtf == null ) error "Missing required param: gtf (set in params_config.yaml)"
def GTF_FILE = file(params.gtf)
if( !GTF_FILE.exists() ) error "GTF not found: ${GTF_FILE}"

def RSCRIPT_FILE = file("${projectDir}/bin/refToKallisto.R")
if( !RSCRIPT_FILE.exists() ) error "R script not found at ${RSCRIPT_FILE}"

// --------- Canal ----------
Channel.fromPath(GTF_FILE).set { GTF_CH }

// --------- Workflow ----------
workflow {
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
}
