process SAMTOOLS_FAIDX {
  tag { "${fasta.baseName}" }
  publishDir "${params.outdir}", mode: 'copy'
  
  cpus 1
  memory params.memory
  time params.time
  container params.container_kallisto_samtools

  input:
    path fasta
  
  output:
    path "${fasta}.fai", emit: fai
  
  script:
    """
  samtools faidx "${fasta}"
  """
}
