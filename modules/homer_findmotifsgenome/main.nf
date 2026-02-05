#!/usr/bin/env nextflow

process FIND_MOTIFS_GENOME {
    label 'process_high'
    container 'ghcr.io/bf528/homer_samtools:latest'
    publishDir "${params.outdir}/motif_analysis", mode: 'copy'

    input:
    tuple val(sample_id), path(peaks_file), path(genome)

    output:
    tuple val(sample_id), path("${sample_id}_motifs"), emit: motif_results
    path("${sample_id}_motifs/knownResults.html"), emit: known_html
    path("${sample_id}_motifs/homerResults.html"), emit: homer_html
    path("${sample_id}_findMotifsGenome.log"), emit: log

    script:
    """
    # Run HOMER motif enrichment analysis
    echo "Starting motif analysis for ${sample_id}..." > ${sample_id}_findMotifsGenome.log
    echo "Peak file: ${peaks_file}" >> ${sample_id}_findMotifsGenome.log
    echo "Genome: ${genome}" >> ${sample_id}_findMotifsGenome.log
    echo "" >> ${sample_id}_findMotifsGenome.log
    
    findMotifsGenome.pl ${peaks_file} \\
        ${genome} \\
        ${sample_id}_motifs \\
        -size 200 \\
        -mask \\
        -preparse \\
        -p ${task.cpus} \\
        >> ${sample_id}_findMotifsGenome.log 2>&1
    
    # Check if motif analysis completed successfully
    if [ -f "${sample_id}_motifs/knownResults.html" ]; then
        echo "" >> ${sample_id}_findMotifsGenome.log
        echo "Motif analysis completed successfully" >> ${sample_id}_findMotifsGenome.log
        echo "Results directory: ${sample_id}_motifs" >> ${sample_id}_findMotifsGenome.log
    else
        echo "" >> ${sample_id}_findMotifsGenome.log
        echo "WARNING: knownResults.html not found - motif analysis may have failed" >> ${sample_id}_findMotifsGenome.log
    fi
    """

    stub:
    """
    mkdir ${sample_id}_motifs
    touch ${sample_id}_motifs/knownResults.html
    touch ${sample_id}_motifs/homerResults.html
    touch ${sample_id}_findMotifsGenome.log
    """
}