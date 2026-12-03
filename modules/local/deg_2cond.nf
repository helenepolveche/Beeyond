process DEG_2COND {
  tag "${cond1_base}-vs-${cond2_base}"
  publishDir { "${params.outdir}/DEG/${cond1_base}-vs-${cond2_base}" }, mode: 'copy'
  
  cpus   2
  memory params.memory
  time   params.time
  container params.container_ref

  input:
  tuple val(cond1_base), path(cond1_csv)
  tuple val(cond2_base), path(cond2_csv)
  path coord_file
  val lfch
  path rscript

  output:
  path "*", emit: deg2cond_results
  path "*_DESeq2_results.xlsx", emit: deg2cond_xlsx

  script:
  """
  Rscript --vanilla "${rscript}" \\
    -a "${cond1_csv}" \\
    -b "${cond2_csv}" \\
    -o "./" \\
    -f ${params.lfch} \\
    -c "${coord_file}"
  """
}
