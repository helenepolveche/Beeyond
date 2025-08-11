process KALLISTO_QUANT {

  tag "${sample_id}"
  publishDir "${params.outdir_kallisto}", mode: 'copy'

  cpus params.threads
  memory params.memory
  time params.time
  container params.container_kallisto

  input:
  tuple val(sample_id), val(condition), path(r1), path(r2), path(index_file)

  output:
  path "${sample_id}", emit: quant_dir
  path "${sample_id}.pseudobam.sam", emit: pseudobam_sam

  script:
  """
  mkdir -p "${sample_id}"
  kallisto quant \
    -i "${index_file}" \
    -t ${task.cpus} \
    -o "${sample_id}" \
    "${r1}" "${r2}" \
    ${ params.pseudobam ? '--pseudobam > ' + sample_id + '.pseudobam.sam' : '' }
  """
}