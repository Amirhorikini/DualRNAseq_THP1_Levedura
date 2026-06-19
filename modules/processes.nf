process FASTQC {
    tag "FastQC em $sample_id"
    
    input:
    tuple val(sample_id), path(reads)
    
    output:
    path "*.{html,zip}"
    
    script:
    """
    fastqc ${reads[0]} ${reads[1]}
    """
}

process SALMON_INDEX {
    tag "Indexando Transcriptoma"
    
    input:
    path transcriptome
    
    output:
    path "salmon_index"
    
    script:
    """
    salmon index -t $transcriptome -i salmon_index
    """
}

process SALMON_QUANT {
    tag "Quantificando $sample_id"
    publishDir "${params.outdir}/salmon_quant/${sample_id}", mode: 'copy'
    
    input:
    path index
    tuple val(sample_id), path(reads)
    
    output:
    path "quant.sf", emit: sf_files
    path "*", emit: logs
    
    script:
    """
    salmon quant -i $index -l A \
        -1 ${reads[0]} -2 ${reads[1]} \
        p 4 --validateMappings -o .
    """
}

process MULTIQC {
    publishDir "${params.outdir}/multiqc", mode: 'copy'
    
    input:
    path files
    
    output:
    path "multiqc_report.html"
    
    script:
    """
    multiqc .
    """
}

process R_ANALYSIS {
    publishDir "${params.outdir}/analise_diferencial", mode: 'copy'
    container 'bioconductor/bioconductor_docker:RELEASE_3_18' // Garante R e pacotes BioC prontos
    
    input:
    path quants
    path metadata
    
    output:
    path "*.csv"
    
    script:
    """
    deg_analysis.R $metadata
    """
}