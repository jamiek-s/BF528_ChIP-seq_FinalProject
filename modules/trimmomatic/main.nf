#!/usr/bin/env nextflow

process TRIMMOMATIC {
    label 'process_single'
    container 'ghcr.io/bf528/trimmomatic:latest'
    publishDir "${params.outdir}/trimmed_fastq", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}_trimmed.fastq.gz"), emit: trimmed_reads
    path("${sample_id}_trim.log"), emit: trim_logs
    
    script:
    """
    trimmomatic SE \\
        -threads ${task.cpus} \\
        $reads \\
        ${sample_id}_trimmed.fastq.gz \\
        LEADING:3 \\
        TRAILING:3 \\
        SLIDINGWINDOW:4:15 \\
        MINLEN:36 \\
        2> ${sample_id}_trim.log
    """

    stub:
    """
    touch ${sample_id}_trimmed.fastq.gz
    touch ${sample_id}_trim.log
    """
}