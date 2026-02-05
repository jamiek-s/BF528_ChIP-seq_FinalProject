#!/usr/bin/env nextflow

process MULTIBWSUMMARY {
    label 'process_low'
    container 'ghcr.io/bf528/deeptools:latest'
    publishDir params.outdir, mode: 'copy'

    input:
    path(bigwig_files)

    output:
    path("bw_all.npz"), emit: npz
    path("bw_all_matrix.tab"), emit: matrix

    script:
    """
    multiBigwigSummary bins \
        -b $bigwig_files \
        -o bw_all.npz \
        --outRawCounts bw_all_matrix.tab \
        -p ${task.cpus}
    """

    stub:
    """
    touch bw_all.npz
    """
}