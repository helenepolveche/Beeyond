process SAMTOOLS_SORT_INDEX {

  tag "${sample_id}"
  publishDir "${params.outdir_kallisto}", mode: 'copy'

  cpus params.threads
  memory params.memory
  time params.time
  container params.container_kallisto_samtools

  input:
  tuple val(sample_id), path(bam_raw)

  output:
  path "${sample_id}/${sample_id}.bam",     emit: bam
  path "${sample_id}/${sample_id}.bam.bai", emit: bai

  script:
  """
  set -euo pipefail
  mkdir -p "${sample_id}"
  
  samtools sort  -@ ${task.cpus} -o "${sample_id}/${sample_id}.bam" "${bam_raw}"
  samtools index  "${sample_id}/${sample_id}.bam"
  """
}
