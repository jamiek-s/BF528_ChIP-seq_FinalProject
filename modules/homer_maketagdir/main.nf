#!/usr/bin/env nextflow

process TAGDIR {
    label 'process_low'
    container 'ghcr.io/bf528/homer_samtools:latest'
    publishDir "${params.outdir}/tagdirs", mode: 'copy'

    input:
    tuple val(sample_id), path(bam_file), path(bai_file)

    output:
    tuple val(sample_id), path("${sample_id}_tags"), emit: tagdir
    path("${sample_id}_tags/tagInfo.txt"), emit: taginfo
    path("${sample_id}_makeTagDirectory.log"), emit: log

    script:
    """
    echo "Creating HOMER tag directory for ${sample_id}..." > ${sample_id}_makeTagDirectory.log
    echo "Input BAM: ${bam_file}" >> ${sample_id}_makeTagDirectory.log
    echo "" >> ${sample_id}_makeTagDirectory.log
    
    # Create tag directory for single-end ATAC-seq data
    makeTagDirectory ${sample_id}_tags \\
        $bam_file \\
        -single \\
        -checkGC \\
        -tbp 1 \\
        -fragLength given \\
        2>> ${sample_id}_makeTagDirectory.log
    
    # Log completion
    echo "" >> ${sample_id}_makeTagDirectory.log
    echo "Tag directory creation completed" >> ${sample_id}_makeTagDirectory.log
    echo "Output directory: ${sample_id}_tags" >> ${sample_id}_makeTagDirectory.log
    
    # Display tag statistics
    if [ -f "${sample_id}_tags/tagInfo.txt" ]; then
        echo "" >> ${sample_id}_makeTagDirectory.log
        echo "Tag Statistics:" >> ${sample_id}_makeTagDirectory.log
        cat ${sample_id}_tags/tagInfo.txt >> ${sample_id}_makeTagDirectory.log
    fi
    """

    stub:
    """
    mkdir ${sample_id}_tags
    touch ${sample_id}_tags/tagInfo.txt
    touch ${sample_id}_makeTagDirectory.log
    """
}