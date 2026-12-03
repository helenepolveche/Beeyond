process KALLISTO_INDEX {

  tag { "${fasta.baseName}" }
  publishDir "${params.kallisto_index_dir}", mode: 'copy'

  cpus params.cpus
  memory params.memory
  time params.time
  container params.container_kallisto_samtools

  input:
  path fasta            // FASTA émis par BEDTOOLS_GETFASTA
  val  index_name       // ex: "GRCh37_GenesAndRT_202408"

  output:
  path "${index_name}.idx", emit: idx

  script:
  """
  kallisto index -k ${params.kmer ?: 31} -i "${index_name}.idx" "${fasta}"
  """
}
