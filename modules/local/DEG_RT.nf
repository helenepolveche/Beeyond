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
  path "${cond_name}/**", emit: deg_dir

  script:
  """
  set -euo pipefail

  stage="${cond_name}_stage"
  rm -rf "\$stage"
  mkdir -p "\$stage"
  for d in ${dirs_list.join(' ')}; do
    dname=\$(basename "\$d")
    ln -s "\$d" "\$stage/\$dname"
  done

  mkdir -p "${cond_name}"
  Rscript --vanilla "${rscript}" \\
    -d "\$stage" \\
    -o "${cond_name}" \\
    -t ${nthreads} \\
    -f ${lfch}

  printf "%s\n" ${dirs_list.join(' ')} > "${cond_name}/kallisto_dirs_used.txt"
  """
}