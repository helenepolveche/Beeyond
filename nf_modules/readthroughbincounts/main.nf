version = "0.1"
// container_url = "lbmc/readthroughbincounts:${version}"
container_url = "xgrand/readthroughbincounts:${version}"


params.grep_that_shit_out = ""
process grep_that_shit {
  container = "${container_url}"
  label "small_mem_mono_cpus"
  tag "$file_id"
  if (params.grep_that_shit_out != "") {
    publishDir "results/${params.grep_that_shit_out}", mode: 'copy'
  }

  input:
    tuple val(file_id), path(gtf)

  output:
    tuple val(file_id), path("*.genes.gtf"), emit: genes_gtf

  script:
"""
grep -P "\tgene\t" ${gtf} > ${file_id}.genes.gtf
"""
}

params.refToKallisto_out = ""
params.RT = ""
params.chr = "1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,X,Y,MT"
params.suffix = "readtrhough"
process refToKallisto {
  container = "${container_url}"
  label "small_mem_mono_cpus"
  tag "$file_id"
  if (params.refToKallisto_out != "") {
    publishDir "results/${params.refToKallisto_out}", mode: 'copy'
  }

  input:
    tuple val(file_id), path(gtf)

  output:
    tuple val(file_id), path("*.bed"), emit: bed_file

  script:
"""
Rscript --vanilla /src/refToKallisto.R -f ${gtf} -o . -s ${params.suffix} -r ${params.RT} -c ${params.chr}
"""
}