#!/usr/bin/env nextflow

process SAMTOOLS_IDX {
    label 'process_single'
    container 'ghcr.io/bf528/samtools:latest'
    publishDir "${params.outdir}/bam_index", mode: 'copy'

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${bam}.bai"), emit: bai

    script:
    """
    samtools index $bam
    """

    stub:
    """
    touch ${bam}.bai
    """
}