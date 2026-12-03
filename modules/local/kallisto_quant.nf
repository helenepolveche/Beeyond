process KALLISTO_QUANT_PSEUDOBAM {

  tag { "${sample_id}" }
  publishDir "${params.outdir_kallisto}", mode: 'copy'

  cpus params.threads
  memory params.memory
  time params.time
  container params.container_kallisto_samtools

  input:
  tuple val(sample_id), val(condition), path(r1), path(r2), path(index_file)

  output:
  path "${sample_id}/pseudoalignments.bam", emit: bam_raw
  path "${sample_id}",                    emit: quant_dir

  script:
  """
  set -euo pipefail
  mkdir -p "${sample_id}"

  kallisto quant \
    -i "${index_file}" \
    -t ${task.cpus} \
    -o "${sample_id}" \
    "${r1}" "${r2}" --pseudobam

  test -s "${sample_id}/pseudoalignments.bam"
  
  """
}
