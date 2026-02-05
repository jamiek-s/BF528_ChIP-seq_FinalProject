#!/usr/bin/env nextflow

process PLOTCORRELATION {
    label 'process_low'
    container 'ghcr.io/bf528/deeptools:latest'
    publishDir params.outdir, mode: 'copy'

    input:
    path(npz_file)

    output:
    path("correlation_matrix_*.tab"), emit: matrix
    path("correlation_*.png"), emit: png

    script:
    """
    plotCorrelation \
        -in $npz_file \
        --corMethod pearson \
        --plotTitle "All Samples - PEARSON Correlation" \
        --whatToPlot heatmap \
        --colorMap RdYlBu_r \
        --plotNumbers \
        --removeOutliers \
        --skipZeros \
        --outFileCorMatrix correlation_matrix_pearson.tab \
        -o correlation_pearson.png \
        --plotFileFormat png
    """

    stub:
    """
    touch correlation_plot.png
    """
}