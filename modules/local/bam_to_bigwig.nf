process BAM_TO_BIGWIG {
  tag { "${bam.baseName}" }
  publishDir "${params.outdir_kallisto}", mode: 'copy'
  
  cpus params.cpus
  memory params.memory
  time params.time
  container params.container_bwtools   // image avec bedtools + bedGraphToBigWig
  
  input:
  tuple val(sample_id), path(bam), path(chrom_sizes)  // TSV 2 colonnes: name \t size
  
  output:
  path "${sample_id}/${sample_id}.bw", emit: bigwig
  
  script:
  """
  set -euo pipefail
  mkdir -p "${sample_id}"
  
  bedtools genomecov -bg -ibam "${bam}" | sort -k1,1 -k2,2n > "${sample_id}/${sample_id}.bedGraph"
  bedGraphToBigWig "${sample_id}/${sample_id}.bedGraph" "${chrom_sizes}" "${sample_id}/${sample_id}.bw"
  
  rm "${sample_id}/${sample_id}.bedGraph"
  
  """
}


