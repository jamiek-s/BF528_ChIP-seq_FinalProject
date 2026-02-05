#!/usr/bin/env nextflow

process POS2BED {
    label 'process_low'
    container 'ghcr.io/bf528/homer_samtools:latest'
    publishDir "${params.outdir}/peaks_bed", mode: 'copy'

    input:
    tuple val(sample_id), path(peaks_txt)

    output:
    tuple val(sample_id), path("${sample_id}_peaks.bed"), emit: bed
    tuple val(sample_id), path("${sample_id}_peaks.narrowPeak"), emit: narrowpeak
    path("${sample_id}_pos2bed.log"), emit: log

    script:
    """
    # Convert HOMER peaks to standard BED format
    pos2bed.pl $peaks_txt > ${sample_id}_peaks.bed 2> ${sample_id}_pos2bed.log

    # Also create narrowPeak format (UCSC compatible) if it's not already generated
    if [ ! -f "${sample_id}_peaks.narrowPeak" ]; then
        pos2bed.pl $peaks_txt > ${sample_id}_peaks.narrowPeak 2>> ${sample_id}_pos2bed.log
    fi

    echo "Conversion completed for $sample_id" >> ${sample_id}_pos2bed.log
    echo "Input: $peaks_txt" >> ${sample_id}_pos2bed.log
    echo "Output: ${sample_id}_peaks.bed" >> ${sample_id}_pos2bed.log
    """

    stub:
    """
    touch ${sample_id}_peaks.bed
    touch ${sample_id}_peaks.narrowPeak
    touch ${sample_id}_pos2bed.log
    """
}