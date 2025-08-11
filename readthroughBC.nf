nextflow.enable.dsl=2

// === Includes des modules ===
include { REF_TO_KALLISTO   } from './modules/local/ref_to_kallisto.nf'
include { BEDTOOLS_GETFASTA } from './modules/local/bedtools_getfasta.nf'
include { KALLISTO_INDEX    } from './modules/local/kallisto_index.nf'
include { KALLISTO_QUANT    } from './modules/local/kallisto_quant.nf'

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

// ressources & containers (publishDir se basent sur params.outdir / outdir_kallisto / kallisto_index_dir)
params.outdir             = params.outdir ?: 'results'
params.cpus               = params.cpus ?: 4
params.memory             = params.memory ?: '8 GB'
params.time               = params.time ?: '12h'

params.container          = params.container ?: 'ref2kallisto:1.0'
params.container_bedtools = params.container_bedtools ?: 'quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_2'
params.container_kallisto = params.container_kallisto ?: 'quay.io/biocontainers/kallisto:0.50.1--h6a68c12_0'

// === Validations essentielles ===
if( params.gtf == null || !file(params.gtf).exists() )
  error "GTF not found: ${params.gtf}"
def RSCRIPT_FILE = file("${projectDir}/bin/refToKallisto.R")
if( !RSCRIPT_FILE.exists() )
  error "R script not found at ${RSCRIPT_FILE}"
if( params.fasta_ref == null || !file(params.fasta_ref).exists() )
  error "Reference FASTA not found: ${params.fasta_ref}"

// === Channels ===
Channel.fromPath(params.gtf).set { GTF_CH }
Channel.fromPath(params.fasta_ref).set { FASTA_REF_CH }

Channel
  .fromFilePairs(params.fastq_glob, flat: true)     // -> (sampleId, [R1,R2])
  .map { sid, reads ->
      def r1 = reads.find { it.name =~ /_R1_/ }
      def r2 = reads.find { it.name =~ /_R2_/ }
      def toks = (sid as String).split('_')
      def condition = (toks.size() >= 2) ? toks[1] : 'NA'
      tuple(sid as String, condition, r1, r2)
  }
  .set { READS_PAIRS }

// === Workflow ===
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

  // 3) FASTA regions -> index kallisto (emit: idx)
  KALLISTO_INDEX(
    BEDTOOLS_GETFASTA.out.fasta,
    params.index_name
  )

  // 4) Quantif (toutes paires fastq) avec l'index produit
  READS_PAIRS
    .combine( KALLISTO_INDEX.out.idx )   // cartésien: une seule idx pour tous les samples
    .map { sid, cond, r1, r2, idx_file ->
      tuple(sid, cond, r1, r2, idx_file)
    }
    .set { READS_WITH_IDX }

  KALLISTO_QUANT( READS_WITH_IDX )
}
