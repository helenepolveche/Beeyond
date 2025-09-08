process DEG_RT {

  tag "${cond_name}"
  publishDir "${params.outdir}/DEG/${cond_name}", mode: 'copy'

  cpus params.cpus
  memory params.memory
  time params.time
  container params.container_deg   // défini dans nextflow.config

  input:
  tuple val(cond_name), val(dirs_list), val(lfch), val(nthreads), path(rscript)

  output:
  tuple val(cond_name), path("./${cond_name}_rawcounts.csv"), emit: rawcounts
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
  
  mv ./rawcounts.csv ./${cond_name}_rawcounts.csv 
  
  printf "%s\\n" ${dirs_list.join(' ')} > "./kallisto_dirs_used.txt"
  
  """
}