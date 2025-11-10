nextflow.enable.dsl=2

/* 
========================================================================================================================
                                                Readthrough Bin Counts
========================================================================================================================

ReadthroughBinCounts analysis pipeline :
 * Pipeline dedicated to readthrough analysis.

Maintainer Héléne Polvèche <helene.polveche@ens-lyon.fr>
Maintainer Xavier Grand <xavier.grand@inserm.fr>

Creation date: 04/01/2024 by Xavier Grand

*/


// === Includes des modules ===
include { REF_TO_KALLISTO   } from './modules/local/ref_to_kallisto.nf'
include { BEDTOOLS_GETFASTA } from './modules/local/bedtools_getfasta.nf'
include { KALLISTO_INDEX    } from './modules/local/kallisto_index.nf'
include { KALLISTO_QUANT_PSEUDOBAM } from './modules/local/kallisto_quant.nf'
include { SAMTOOLS_SORT_INDEX      } from './modules/local/samtools_sort_index.nf'
include { SAMTOOLS_FAIDX      } from './modules/local/samtools_faidx.nf'
include { BAM_TO_BIGWIG    } from './modules/local/bam_to_bigwig.nf'
include { DEG_RT } from './modules/local/DEG_RT.nf'
include { DEG_2COND } from './modules/local/deg_2cond.nf'
include { COV_IMG } from './modules/local/cov_image.nf'

// === Params (écrasés par -params-file) ===
// ref_to_kallisto 
params.gtf                = params.gtf ?: null
params.suffix             = params.suffix ?: 'readthrough_20250811'
params.rt_kb              = params.rt_kb ?: 10000
params.chr_list           = params.chr_list ?: '1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,X,Y,MT'
params.min_exons          = params.min_exons ?: 1
params.min_last_exon_bp   = params.min_last_exon_bp ?: 1
params.threads            = params.threads ?: 6

// bedtools getfasta (genome + bed -> fasta)
params.fasta_ref          = params.fasta_ref ?: null
params.fasta_output_name  = params.fasta_output_name ?: 'genome.fasta'

// kallisto
params.index_name         = params.index_name ?: 'GenesAndRT'
params.kallisto_index_dir = params.kallisto_index_dir ?: 'data/kallisto_idx'
params.outdir_kallisto    = params.outdir_kallisto ?: 'data/kallisto'
params.fastq_glob         = params.fastq_glob ?: 'data/fastq/*_{R1,R2}_cutadapt_match.fastq.gz'

// DEG last exons vs RT 
params.deg_lfch           = params.deg_lfch ?: 4
params.deg_outdir_base    = params.deg_outdir_base ?: "results/DEG"

// DEG RT in condition
params.lfch               = params.lfch ?: 0.4 

// cov img 
params.binSize            = params.binSize ?: 50
params.threshold_min      = params.threshold_min ?: 2
params.n_consecutive      = params.n_consecutive ?: 2
params.threads_img        = params.threads_img ?: 2

// ressources & containers (publishDir se basent sur params.outdir / outdir_kallisto / kallisto_index_dir)
params.outdir             = params.outdir ?: 'results'
params.cpus               = params.cpus ?: 4
params.memory             = params.memory ?: '12 GB'
params.time               = params.time ?: '12h'

// === Validations essentielles ===
if( params.gtf == null || !file(params.gtf).exists() )
  error "GTF not found: ${params.gtf}"
  
def RSCRIPT_FILE = file("${projectDir}/bin/refToKallisto.R")
if( !RSCRIPT_FILE.exists() )
  error "R script not found at ${RSCRIPT_FILE}"
  
def DEG_RSCRIPT = file("${projectDir}/bin/DEG_RT.R")
if( !DEG_RSCRIPT.exists() )
  error "R script not found at ${DEG_RSCRIPT}"
  
def DEGBTW_RSCRIPT = file("${projectDir}/bin/DEG_2cond.R")
if( !DEGBTW_RSCRIPT.exists() )
  error "R script not found at ${DEGBTW_RSCRIPT}"
  
def COV_RSCRIPT = file("${projectDir}/bin/pseudoCounts.R")
if( !COV_RSCRIPT.exists() )
  error "R script not found at ${COV_RSCRIPT}"
  
if( params.fasta_ref == null || !file(params.fasta_ref).exists() )
  error "Reference FASTA not found: ${params.fasta_ref}"

// === Channels ===
Channel.fromPath(params.gtf).set { GTF_CH }
Channel.fromPath(params.fasta_ref).set { FASTA_REF_CH }

// Construire (sid, condition, R1, R2) proprement
Channel
  .fromFilePairs(params.fastq_glob, size: 2)   // <-- size:2 garantit 2 fichiers par clé
  .map { sid, reads ->                         // reads est une ArrayList [R1, R2]
    def r1 = reads.find { it.name =~ /_R1/ }
    def r2 = reads.find { it.name =~ /_R2/ }
    assert r1 && r2 : "R1/R2 introuvables pour ${sid} (pattern: ${params.fastq_glob})"
    def toks = (sid as String).split('_')
    def cond = (toks.size() >= 2) ? toks[1] : 'NA'
    tuple(sid as String, cond, r1, r2)         // <-- UN tuple, pas d’appel de process 
  }
  //.view { "READS_PAIRS => ${it}" }             // debug: montre bien les .fastq.gz
  .set { READS_PAIRS }

// ==================== Workflow ====================
workflow {

  // 1) GTF -> BEDs (emit: genes_and_rt)
  REF_TO_KALLISTO(
    GTF_CH,
    RSCRIPT_FILE,
    params.suffix,
    params.rt_kb as int,
    params.chr_list,
    params.min_exons as int,
    params.min_last_exon_bp as int,
    params.threads as int
  )

  // 2) (Genome FASTA + BED) -> FASTA régions (emit: fasta)
  BEDTOOLS_GETFASTA(
    FASTA_REF_CH,
    REF_TO_KALLISTO.out.genes_and_rt,
    params.fasta_output_name
  )
  // 2bis) Index .fai du FASTA régions
  SAMTOOLS_FAIDX( BEDTOOLS_GETFASTA.out.fasta )
  
  // 3) FASTA régions -> index kallisto (emit: idx)
  KALLISTO_INDEX(
    BEDTOOLS_GETFASTA.out.fasta,
    params.index_name
  )

  // 4) Quantif pour toutes les paires
  READS_PAIRS
    //.view()
    .combine( KALLISTO_INDEX.out.idx )
    .map { sid, cond, r1, r2, idx -> tuple(sid, cond, r1, r2, idx) }
    .set { READS_WITH_IDX }
    

  KALLISTO_QUANT_PSEUDOBAM( READS_WITH_IDX )

  KALLISTO_QUANT_PSEUDOBAM.out.bam_raw
    .map { bam_raw -> tuple(bam_raw.parent.baseName as String, bam_raw) }
    .set { RAW_BAMS }

  SAMTOOLS_SORT_INDEX( RAW_BAMS )

  // 5) BAM -> BigWig
  SAMTOOLS_SORT_INDEX.out.bam
    .combine( REF_TO_KALLISTO.out.chrom_sizes )
    .map { bam, chrom_sizes -> tuple(bam.baseName, bam, chrom_sizes) }
    .set { BAM_WITH_SIZES }
  
  BAM_TO_BIGWIG( BAM_WITH_SIZES )
  
  // Tous les dossiers d’échantillons générés par Kallisto
  //ALL_KALLISTO_DIRS = Channel
  //.fromPath("${params.outdir_kallisto}/*", type: 'dir')
  
  //println ">>> outdir_kallisto = ${params.outdir_kallisto}"
  
  //Channel
  //.fromPath("${params.outdir_kallisto}/*", type: 'dir')
  //.view { "ALL_KALLISTO_DIR => $it \t isDir: ${it.isDirectory()}" }
  //.set { ALL_KALLISTO_DIRS }
  
  KALLISTO_QUANT_PSEUDOBAM.out.quant_dir
  .map { dir ->
    //println ">> Quant dir found: ${dir}"
    dir
  }
  .map { it -> file(it.toString()) } // Convertit en File pour accéder à .name et .baseName
  //.view { "ALL_KALLISTO_DIR => ${it.baseName}" }
  .set { ALL_KALLISTO_DIRS }
  
  // Condition 1
  ALL_KALLISTO_DIRS
    .filter { it.baseName.startsWith(params.deg_cond1_prefix as String) }
    //.view { "COND1 DIR => ${it.baseName}" }
    .collect()
    //.view { "COND1 COLLECTED => ${it*.baseName}" }
    .map { dirs -> 
      //println "Mapping condition 1: ${dirs*.baseName}"
      tuple(params.deg_cond1_name, dirs, params.deg_lfch as int, params.cpus as int, DEG_RSCRIPT)
    }
    .set { DEG_IN1 }
  
  // Condition 2
  ALL_KALLISTO_DIRS
    .filter { it.baseName.startsWith(params.deg_cond2_prefix as String) }
    //.view { "COND2 DIR => ${it.baseName}" }
    .collect()
    //.view { "COND2 COLLECTED => ${it*.baseName}" }
    .map { dirs -> 
      //println "Mapping condition 2: ${dirs*.baseName}"
      tuple(params.deg_cond2_name, dirs, params.deg_lfch as int, params.cpus as int, DEG_RSCRIPT)
    }
    .set { DEG_IN2 }

  // Fusion = 1 seul canal
  DEG_IN1
    .mix(DEG_IN2)
    .set { DEG_IN }

  //DEG_IN
  //  .join(KALLISTO_READY)
  //  .set { DEG_IN_SYNC }

  //DEG_IN.view { "DEG_IN received: $it" }
  
  //DEG_IN.ifEmpty {
  //  error "No DEG_IN data found! Check your deg_cond1_prefix and deg_cond2_prefix"
  //}

  // Lancement différé de DEG_RT
  DEG_RT( DEG_IN )
  
  //DEG RT btw conditions
  def deg_rawcounts_ch = DEG_RT.out.rawcounts

  def deg_cond1_ch = deg_rawcounts_ch.filter { name, file -> name == params.deg_cond1_name }
  def deg_cond2_ch = deg_rawcounts_ch.filter { name, file -> name == params.deg_cond2_name }
  
  def coord_file_ch = REF_TO_KALLISTO.out.genes_and_rt_xlsx
  
  DEG_2COND(
    deg_cond1_ch,
    deg_cond2_ch,
    coord_file_ch,
    params.lfch,
    DEGBTW_RSCRIPT
  )

  COV_IMG(
    params.deg_cond1_name,
    params.deg_cond2_name,
    DEG_2COND.out.deg2cond_xlsx, // xlsx
    file(params.outdir_kallisto), 
    params.binSize as int,
    params.threshold_min as int,
    params.n_consecutive as int,
    params.threads_img as int,
    COV_RSCRIPT
  )
  
  workflow.onComplete {
    log.info "Workflow finished: all processes executed successfully"
  }


}


// une visualisation type Gantt ou DAG pour ton pipeline Nextflow







