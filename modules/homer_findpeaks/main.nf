#!/usr/bin/env nextflow

process FINDPEAKS {
    label 'process_medium'
    container 'ghcr.io/bf528/homer_samtools:latest'
    publishDir "${params.outdir}/peaks", mode: 'copy'

    input:
    tuple val(sample_id), path(tagdir)

    output:
    tuple val(sample_id), path("${sample_id}_peaks.txt"), emit: peaks
    tuple val(sample_id), path("${sample_id}_peaks.narrowPeak"), emit: narrowpeak
    tuple val(sample_id), path("${sample_id}_peaks.bed"), emit: bed
    path("${sample_id}_findPeaks.log"), emit: log
    path("${sample_id}_peak_stats.txt"), emit: stats

    script:
    """
    # Run findPeaks with dnase style for ATAC-seq data
    # This calls peaks without a control/input sample
    findPeaks $tagdir \\
        -style dnase \\
        -o ${sample_id}_peaks.txt \\
        -localSize 50000 \\
        -size 150 \\
        -minDist 50 \\
        -fragLength given \\
        -F 2 \\
        2> ${sample_id}_findPeaks.log

    # Convert to narrowPeak format for UCSC genome browser compatibility
    pos2bed.pl ${sample_id}_peaks.txt > ${sample_id}_peaks.narrowPeak 2>> ${sample_id}_findPeaks.log

    # Convert to standard BED format for broader compatibility
    awk 'BEGIN{OFS="\\t"} !/^#/ && NR>1 {print \$2, \$3, \$4, \$1, \$6, \$5}' ${sample_id}_peaks.txt > ${sample_id}_peaks.bed 2>> ${sample_id}_findPeaks.log

    # Generate comprehensive peak statistics for quality assessment
    echo "==================================================================" > ${sample_id}_peak_stats.txt
    echo "Peak Calling Statistics for Sample: ${sample_id}" >> ${sample_id}_peak_stats.txt
    echo "==================================================================" >> ${sample_id}_peak_stats.txt
    echo "" >> ${sample_id}_peak_stats.txt
    echo "INPUT PARAMETERS:" >> ${sample_id}_peak_stats.txt
    echo "----------------" >> ${sample_id}_peak_stats.txt
    echo "Tag Directory:       $tagdir" >> ${sample_id}_peak_stats.txt
    echo "Peak Calling Style:  dnase (optimized for ATAC-seq/open chromatin)" >> ${sample_id}_peak_stats.txt
    echo "Fragment Length:     given (from actual data)" >> ${sample_id}_peak_stats.txt
    echo "Local Background:    50000 bp" >> ${sample_id}_peak_stats.txt
    echo "Peak Size:           150 bp" >> ${sample_id}_peak_stats.txt
    echo "Minimum Peak Distance: 50 bp" >> ${sample_id}_peak_stats.txt
    echo "Fold Enrichment:     2" >> ${sample_id}_peak_stats.txt
    echo "" >> ${sample_id}_peak_stats.txt
    echo "RESULTS SUMMARY:" >> ${sample_id}_peak_stats.txt
    echo "---------------" >> ${sample_id}_peak_stats.txt
    echo "Total Peaks Called:  \$(tail -n +2 ${sample_id}_peaks.txt | wc -l)" >> ${sample_id}_peak_stats.txt
    echo "Peak File:          ${sample_id}_peaks.txt" >> ${sample_id}_peak_stats.txt
    echo "narrowPeak File:    ${sample_id}_peaks.narrowPeak" >> ${sample_id}_peak_stats.txt
    echo "BED File:           ${sample_id}_peaks.bed" >> ${sample_id}_peak_stats.txt
    echo "" >> ${sample_id}_peak_stats.txt
    echo "Analysis completed on: \$(date)" >> ${sample_id}_peak_stats.txt
    """
    
    stub:
    """
    touch ${sample_id}_peaks.txt
    touch ${sample_id}_peaks.narrowPeak
    touch ${sample_id}_peaks.bed
    touch ${sample_id}_findPeaks.log
    touch ${sample_id}_peak_stats.txt
    """
}