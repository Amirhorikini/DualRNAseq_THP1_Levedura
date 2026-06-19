nextflow.enable.dsl=2

// Parâmetros editáveis do Pipeline
params.reads = "$baseDir/data/*_{1,2}.fastq.gz"
params.transcriptome = "$baseDir/data/hg38_transcripts.fa"
params.metadata = "$baseDir/data/metadata.csv"
params.outdir = "$baseDir/resultados"

log.info """\
    ======================================================
    D U A L   R N A - S E Q   P I P E L I N E   ( T H P 1 )
    ======================================================
    Leituras FastQ : ${params.reads}
    Transcriptoma  : ${params.transcriptome}
    Metadados      : ${params.metadata}
    Diretório Out  : ${params.outdir}
    ======================================================
    """
    .stripIndent()

// Importação dos Módulos Isolados
include { FASTQC       } from './modules/processes.nf'
include { SALMON_INDEX } from './modules/processes.nf'
include { SALMON_QUANT } from './modules/processes.nf'
include { MULTIQC      } from './modules/processes.nf'
include { R_ANALYSIS   } from './modules/processes.nf'

workflow {
    // 1. Canal das Amostras
    ch_reads = Channel.fromFilePairs(params.reads, checkIfExists: true)
    
    // 2. Controle de Qualidade
    FASTQC(ch_reads)
    
    // 3. Indexação do Transcriptoma Humano (Hg38)
    ch_index = SALMON_INDEX(params.transcriptome)
    
    // 4. Quantificação de Expressão com Salmon
    ch_quants = SALMON_QUANT(ch_index, ch_reads)
    
    // 5. Agrupamento de relatórios para o MultiQC
    ch_multiqc_inputs = FASTQC.out.mix(SALMON_QUANT.out.logs).collect()
    MULTIQC(ch_multiqc_inputs)
    
    // 6. Análise Estatística Avançada e Interseção (R)
    R_ANALYSIS(SALMON_QUANT.out.sf_files.collect(), params.metadata)
}