process BEDTOOLS_GETFASTA {
  
  tag "${bed.baseName}"
  publishDir "${params.outdir}", mode: 'copy'
  
  cpus   params.cpus
  memory params.memory
  time   params.time
  container params.container_bedtools  
  
  input:
  path fasta_ref     // Fichier FASTA  ref
  path bed           // Fichier BED (ccordinates)
  val  output_name   // Nom du fichier FASTA output
  
  output:
    path "${output_name}"
  
  script:
    """
    bedtools getfasta \
      -nameOnly \
      -fi "${fasta_ref}" \
      -bed "${bed}" \
      -fo "${output_name}"
    """
}
