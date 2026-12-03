process REF_TO_KALLISTO {

    tag { "${gtf.baseName}" }
    publishDir "${params.outdir}", mode: 'copy'

    cpus   params.cpus
    memory params.memory
    time   params.time
    container params.container_ref

    input:
    path gtf
    path rscript
    val  suffix
    val  rt_kb
    val  chr_list
    val  min_exons
    val  min_last_exon_bp
    val  threads

    output:
    path "LastExons_*_${suffix}.bed"
    path "RT_*_${suffix}.bed"
    path "Genes_*_${suffix}.bed"
    path "RT-Only_correctedStartGenes_*_${suffix}.bed"
    path "GenesAndRT_*_${suffix}.bed", emit: genes_and_rt
    path "GenesAndRT_infos_*_${suffix}.xlsx", emit: genes_and_rt_xlsx
    path "genome.chrom.sizes_${suffix}.csv", emit: chrom_sizes

    script:
    """
    Rscript "${rscript}" \
      --file "${gtf}" \
      --out  ./ \
      --suffix "${suffix}" \
      --RT ${rt_kb} \
      --chr "${chr_list}" \
      --nbr_exons ${min_exons} \
      --size_mini_lastexon ${min_last_exon_bp} \
      --threads ${threads}
    """
}
