process BEDTOOLS_GETFASTA {

  tag { "${bed.baseName}" }
  publishDir "${params.outdir}", mode: 'copy'

  cpus params.cpus
  memory params.memory
  time params.time
  container params.container_bwtools

  input:
  path fasta_ref
  path bed
  val  output_name

  output:
  path "${output_name}", emit: fasta  

  script:
  """
  bedtools getfasta \
    -nameOnly \
    -fi "${fasta_ref}" \
    -bed "${bed}" \
    -fo "${output_name}"
  """
}
