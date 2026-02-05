#!/usr/bin/env nextflow

process PLOTPROFILE {
    label 'process_low'
    container 'ghcr.io/bf528/deeptools:latest'
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(sample_id), path(matrix_file)

    output:
    tuple val(sample_id), path("${sample_id}_profile.png")

    script:
    """
    plotProfile \
        -m ${matrix_file} \
        -o ${sample_id}_profile.png \
        --perGroup \
        --plotTitle "${sample_id} Profile" \
        --colors blue
    """

    stub:
    """
    touch ${sample_id}_signal_coverage.png
    """
}