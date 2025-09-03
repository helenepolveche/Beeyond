process DEG_RT {

  tag "${cond_name}"
  publishDir "${params.outdir}/DEG/${cond_name}", mode: 'copy'

  cpus params.deg_threads
  memory params.memory
  time params.time
  container params.container_deg   // défini dans nextflow.config

  input:
  tuple val(cond_name), val(dirs_list), val(lfch), val(nthreads), path(rscript)

  output:
  tuple val(cond_name), path("rawcounts.csv"), emit: rawcounts
  path "*.pdf", emit: deg_pdf
  path "*.csv"
  
  script:
  """
  set -euo pipefail
  
  stage="${cond_name}_stage/"
  mkdir -p "\$stage"
  
  for d in ${dirs_list.join(' ')}; do
    dname=\$(basename "\$d")
    ln -s "\$d" "\$stage/\$dname"
  done
  
  Rscript --vanilla "${rscript}" \\
    -d "\$stage" \\
    -o "." \\
    -t ${nthreads} \\
    -f ${lfch}
  
  """
}