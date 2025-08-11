nextflow.enable.dsl=2

process REF_TO_KALLISTO {
  tag "${gtf.baseName}"
  publishDir: "${params.outdir}", mode: 'copy'
  
  cpus   params.cpus
  memory params.memory
  time   params.time
  
  // container: profil "docker" ou "singularity"
  container params.container
  
  input:
  path gtf                      // GTF en entrée
  path rscript                  // Chemin vers refToKallisto.R
  val  suffix                   // string
  val  rt_kb                    // int (ex: 10000)
  val  chr_list                 // string "1,2,...,X,Y,MT"
  val  min_exons                // int
  val  min_last_exon_bp         // int
  val  threads                  // int
  
  output:
  path "LastExons_*_${suffix}.bed"
  path "RT_*_${suffix}.bed"
  path "Genes_*_${suffix}.bed"
  path "RT-Only_correctedStartGenes_*_${suffix}.bed"
  path "GenesAndRT_*_${suffix}.bed"
  path "GenesAndRT_infos_*_${suffix}.xlsx"
  path "genome.chrom.sizes_${suffix}.csv"
  
  """
    Rscript ${rscript} \
      --file ${gtf} \
      --out  ./ \
      --suffix ${suffix} \
      --RT ${rt_kb} \
      --chr "${chr_list}" \
      --nbr_exons ${min_exons} \
      --size_mini_lastexon ${min_last_exon_bp} \
      --threads ${threads}
    """
}
