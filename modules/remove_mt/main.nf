#!/usr/bin/env nextflow

process REMOVE_MT {
    label 'process_medium'
    container 'ghcr.io/bf528/homer_samtools:latest'
    publishDir "${params.outdir}/filtered_bam", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai)

    output:
    tuple val(sample_id), path("${sample_id}_noMT.bam"), emit: bam
    path("${sample_id}_mt_stats.txt"), emit: stats

    script:
    """
    # Get chromosome list excluding mitochondrial
    samtools idxstats ${bam} | awk '\$1 !~ /^(chr)?[MmTt]/ && \$1 != "*" {print \$1}' > keep_chroms.txt
    
    # Count reads before
    total_before=\$(samtools view -c ${bam})
    
    # Filter using xargs (safe for special chars)
    cat keep_chroms.txt | xargs samtools view -b ${bam} > ${sample_id}_noMT.bam
    
    # Count reads after
    total_after=\$(samtools view -c ${sample_id}_noMT.bam)
    
    # Calculate stats using awk instead of bc
    mt_reads=\$((total_before - total_after))
    if [ \$total_before -gt 0 ]; then
        mt_percent=\$(awk -v mt=\$mt_reads -v total=\$total_before 'BEGIN {printf "%.2f", 100*mt/total}')
    else
        mt_percent=0
    fi
    
    # Create simple stats file
    echo "Sample: ${sample_id}" > ${sample_id}_mt_stats.txt
    echo "Total reads: \$total_before" >> ${sample_id}_mt_stats.txt
    echo "Non-MT reads: \$total_after" >> ${sample_id}_mt_stats.txt
    echo "MT reads removed: \$mt_reads" >> ${sample_id}_mt_stats.txt
    echo "MT percentage: \$mt_percent%" >> ${sample_id}_mt_stats.txt
    """

    stub:
    """
    touch ${sample_id}_noMT.bam
    touch ${sample_id}_mt_stats.txt
    """
}