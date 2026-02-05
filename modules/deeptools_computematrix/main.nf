#!/usr/bin/env nextflow

process COMPUTEMATRIX {
    label 'process_medium'
    container 'ghcr.io/bf528/deeptools:latest'
    publishDir "${params.outdir}/tss_matrix", mode: 'copy'

    input:
    tuple val(sample_id), path(bigwig)
    path(tss_bed)

    output:
    tuple val(sample_id), path("${sample_id}_matrix.gz"), emit: matrix
    tuple val(sample_id), path("${sample_id}_matrix.tab"), emit: table
    path("${sample_id}_computeMatrix.log"), emit: log

    script:
    """
    computeMatrix reference-point \\
        -S ${bigwig} \\
        -R ${tss_bed} \\
        -o ${sample_id}_matrix.gz \\
        --outFileNameMatrix ${sample_id}_matrix.tab \\
        --referencePoint TSS \\
        -b 2000 -a 2000 \\
        --binSize 10 \\
        --skipZeros \\
        --numberOfProcessors ${task.cpus} \\
        2> ${sample_id}_computeMatrix.log
    """

    stub:
    """
    touch ${sample_id}_matrix.gz
    touch ${sample_id}_matrix.tab
    touch ${sample_id}_computeMatrix.log
    """
}