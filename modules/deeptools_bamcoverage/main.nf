#!/usr/bin/env nextflow

process BAMCOVERAGE {
    label 'process_single'
    container 'ghcr.io/bf528/deeptools:latest'
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(sample_id), path(sorted_bam), path("${sorted_bam}.bai")

    output:
    tuple val(sample_id), path("${sample_id}.bw"), emit: bigwig

    script:
    """
    bamCoverage \\
        -b ${sorted_bam} \\
        -o ${sample_id}.bw \\
        --binSize 50 \\
        --normalizeUsing RPGC \\
        --effectiveGenomeSize 2652783500 \\
        --ignoreForNormalization chrX chrY chrM \\
        --extendReads 200 \\
        --numberOfProcessors ${task.cpus}
    """

    stub:
    """
    touch ${sample_id}.bw
    """
}
