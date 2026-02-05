#!/usr/bin/env nextflow

process ANNOTATE {
    label 'process_medium'
    container 'ghcr.io/bf528/homer_samtools:latest'
    publishDir "${params.outdir}/annotation", mode: 'copy'

    input:
    tuple val(sample_id), path(peaks), path(genome), path(gtf)

    output:
    tuple val(sample_id), path("${sample_id}_annotated.txt"), emit: annotated_peaks
    tuple val(sample_id), path("${sample_id}_annotation_summary.txt"), emit: summary
    path("${sample_id}_annotatePeaks.log"), emit: log

    script:
    """
    # Annotate peaks with gene information
    echo "Starting annotation of peaks for ${sample_id}..." > ${sample_id}_annotatePeaks.log
    echo "Peak file: $peaks" >> ${sample_id}_annotatePeaks.log
    echo "Genome: $genome" >> ${sample_id}_annotatePeaks.log
    echo "GTF: $gtf" >> ${sample_id}_annotatePeaks.log
    echo "" >> ${sample_id}_annotatePeaks.log
    
    # Run annotatePeaks.pl
    annotatePeaks.pl $peaks \\
        $genome \\
        -gtf $gtf \\
        -annStats ${sample_id}_annotation_summary.txt \\
        > ${sample_id}_annotated.txt \\
        2>> ${sample_id}_annotatePeaks.log
    
    # Create annotation summary if it doesn't exist
    if [ ! -f ${sample_id}_annotation_summary.txt ]; then
        echo "Warning: -annStats did not create summary file" >> ${sample_id}_annotatePeaks.log
        
        # Create a basic summary
        echo "Annotation Summary for ${sample_id}" > ${sample_id}_annotation_summary.txt
        echo "======================================" >> ${sample_id}_annotation_summary.txt
        echo "" >> ${sample_id}_annotation_summary.txt
        echo "Total peaks annotated: \$(tail -n +2 ${sample_id}_annotated.txt | wc -l)" >> ${sample_id}_annotation_summary.txt
        echo "" >> ${sample_id}_annotation_summary.txt
        
        # Count genomic feature distribution
        echo "Genomic Feature Distribution:" >> ${sample_id}_annotation_summary.txt
        echo "----------------------------" >> ${sample_id}_annotation_summary.txt
        tail -n +2 ${sample_id}_annotated.txt | cut -f8 | sort | uniq -c | \\
            awk '{printf "%-30s %d\\n", \$2, \$1}' >> ${sample_id}_annotation_summary.txt
    fi

    echo "" >> ${sample_id}_annotatePeaks.log
    echo "Annotation completed successfully" >> ${sample_id}_annotatePeaks.log
    echo "Annotated peaks saved to: ${sample_id}_annotated.txt" >> ${sample_id}_annotatePeaks.log
    echo "Summary saved to: ${sample_id}_annotation_summary.txt" >> ${sample_id}_annotatePeaks.log
    """

    stub:
    """
    touch ${sample_id}_annotated.txt
    touch ${sample_id}_annotation_summary.txt
    touch ${sample_id}_annotatePeaks.log
    """
}