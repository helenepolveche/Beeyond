nextflow.enable.dsl=2

include { REF_TO_KALLISTO } from './modules/local/ref_to_kallisto.nf'

params.gtf        = "data/Homo_sapiens.GRCh37.75.gtf"
params.script     = "bin/refToKallisto.R"
params.outdir     = "results"
params.suffix     = "readthrough_20250811"
params.rt_kb      = 10000
params.chr_list   = "1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,X,Y,MT"
params.min_exons  = 1
params.min_last_exon_bp = 1
params.threads    = 6

// ressources
params.cpus   = 6
params.memory = "16 GB"
params.time   = "12h"

// env
params.container = "ref2kallisto:1.0"  // NULL

workflow {
  Channel
  .fromPath(params.gtf)
  .set { GTF }
  
  REF_TO_KALLISTO(
    GTF,
    file(params.script),
    params.suffix,
    params.rt_kb,
    params.chr_list,
    params.min_exons,
    params.min_last_exon_bp,
    params.threads
  )
}
