process COV_IMG {
  tag "Images generation"
  //publishDir "${params.outdir}/DEG/${cond1_base}-vs-${cond2_base}", mode: 'copy'
  
  memory params.memory
  time   params.time
  cpus params.threads_img
  container params.container_deg

  input: // il faut le fichier xlsx, cond1 et cond2 et dossier kallisto
  val deg_cond1_name
  val deg_cond2_name
  path deg2cond_xlsx
  path kallisto_parent_dir
  val binSize 
  val threshold_min 
  val n_consecutive 
  val threads_img
  path rscript

  output:
  path "*", emit: img_results

  script:
  """
  Rscript --vanilla "${rscript}" \\
    -a "${deg_cond1_name}" \\
    -b "${deg_cond2_name}" \\
    -x "${deg2cond_xlsx}" \\
    -w "${kallisto_parent_dir}" \\
    -o "./" \\
    -t ${threads_img} \\
    -B ${binSize} \\
    -m ${threshold_min} \\
    -n ${n_consecutive}
  """
}