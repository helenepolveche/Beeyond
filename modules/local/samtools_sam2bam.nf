process SAMTOOLS_SAM2BAM_SORT_INDEX {
  tag { "${sam.baseName}" }
  publishDir "${params.outdir_kallisto}", mode: 'copy'
  
  params.cpus
  memory params.memory
  time params.time
  container params.container_samtools

  input:
  tuple val(sample_id), path(sam), path(fai)   // .fai du FASTA régions
  
  output:
  path "${sample_id}.bam", emit: bam
  path "${sample_id}.bam.bai", emit: bai
  
  script:
  """
  set -euo pipefail
  # Convertit, ajoute @SQ depuis le .fai, trie et indexe
  samtools view -bS -t "${fai}" "${sam}" \
    | samtools sort -@ ${task.cpus} -o "${sample_id}.bam" -
  samtools index "${sample_id}.bam"
  """
}
