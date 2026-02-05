#!/usr/bin/env nextflow

process CALCULATE_FRIP {
    label 'process_single'
    container 'ghcr.io/bf528/samtools:latest'
    publishDir "${params.outdir}/frip", mode: 'copy'

    input:
    tuple val(sample_id), path(bam), path(bai), path(bed)

    output:
    tuple val(sample_id), path("${sample_id}_frip.txt"), emit: frip_report
    path("${sample_id}_frip_summary.txt"), emit: frip_summary
    path("${sample_id}_frip.log"), emit: log

    script:
    """
    echo "Starting FRiP calculation for ${sample_id}..." > ${sample_id}_frip.log
    echo "BAM file: ${bam}" >> ${sample_id}_frip.log
    echo "Peak file: ${bed}" >> ${sample_id}_frip.log
    echo "" >> ${sample_id}_frip.log
    
    # Count total mapped reads (exclude unmapped and secondary alignments)
    echo "Counting total mapped reads..." >> ${sample_id}_frip.log
    total_reads=\$(samtools view -c -F 260 ${bam})
    echo "Total mapped reads: \$total_reads" >> ${sample_id}_frip.log
    
    # Count total peaks
    total_peaks=\$(wc -l < ${bed})
    echo "Total peaks: \$total_peaks" >> ${sample_id}_frip.log
    echo "" >> ${sample_id}_frip.log
    
    # Count reads overlapping peaks using samtools view with BED regions
    echo "Counting reads in peaks..." >> ${sample_id}_frip.log
    reads_in_peaks=\$(samtools view -c -L ${bed} -F 260 ${bam})
    echo "Reads in peaks: \$reads_in_peaks" >> ${sample_id}_frip.log
    echo "" >> ${sample_id}_frip.log
    
    # Calculate FRiP score
    if [ \$total_reads -eq 0 ]; then
        frip=0.0000
        echo "WARNING: No mapped reads found!" >> ${sample_id}_frip.log
    else
        frip=\$(awk -v rip=\$reads_in_peaks -v total=\$total_reads 'BEGIN {printf "%.4f", rip/total}')
    fi
    
    echo "FRiP score: \$frip" >> ${sample_id}_frip.log
    
    # Calculate percentage
    frip_percent=\$(awk -v f=\$frip 'BEGIN {printf "%.2f", f*100}')
    
    # Determine quality assessment (using awk instead of bc)
    quality="FAIL"
    interpretation="Poor enrichment - troubleshoot library or peak calling"
    
    if awk -v f=\$frip 'BEGIN {exit !(f >= 0.3)}'; then
        quality="PASS"
        interpretation="Good enrichment at peaks"
    elif awk -v f=\$frip 'BEGIN {exit !(f >= 0.2)}'; then
        quality="MARGINAL"
        interpretation="Acceptable enrichment"
    fi
    
    echo "Quality: \$quality" >> ${sample_id}_frip.log
    echo "" >> ${sample_id}_frip.log
    
    # Generate main FRiP report
    echo "==================================================================" > ${sample_id}_frip.txt
    echo "FRiP (Fraction of Reads in Peaks) Analysis: ${sample_id}" >> ${sample_id}_frip.txt
    echo "==================================================================" >> ${sample_id}_frip.txt
    echo "" >> ${sample_id}_frip.txt
    echo "INPUT FILES:" >> ${sample_id}_frip.txt
    echo "-----------" >> ${sample_id}_frip.txt
    echo "BAM file:  ${bam}" >> ${sample_id}_frip.txt
    echo "BAI file:  ${bai}" >> ${sample_id}_frip.txt
    echo "Peak file: ${bed}" >> ${sample_id}_frip.txt
    echo "" >> ${sample_id}_frip.txt
    
    echo "RESULTS:" >> ${sample_id}_frip.txt
    echo "-------" >> ${sample_id}_frip.txt
    echo "Total mapped reads:     \$total_reads" >> ${sample_id}_frip.txt
    echo "Total peaks:            \$total_peaks" >> ${sample_id}_frip.txt
    echo "Reads in peaks:         \$reads_in_peaks" >> ${sample_id}_frip.txt
    echo "Reads outside peaks:    \$((total_reads - reads_in_peaks))" >> ${sample_id}_frip.txt
    echo "" >> ${sample_id}_frip.txt
    echo "FRiP Score:             \$frip" >> ${sample_id}_frip.txt
    echo "FRiP Percentage:        \${frip_percent}%" >> ${sample_id}_frip.txt
    echo "" >> ${sample_id}_frip.txt
    
    echo "QUALITY ASSESSMENT:" >> ${sample_id}_frip.txt
    echo "------------------" >> ${sample_id}_frip.txt
    echo "Quality rating: \$quality" >> ${sample_id}_frip.txt
    echo "Interpretation: \$interpretation" >> ${sample_id}_frip.txt
    echo "" >> ${sample_id}_frip.txt
    
    echo "EXPECTED RANGES FOR ATAC-SEQ:" >> ${sample_id}_frip.txt
    echo "-----------------------------" >> ${sample_id}_frip.txt
    echo "  FRiP >= 0.3 (30%):  PASS - Good enrichment" >> ${sample_id}_frip.txt
    echo "  FRiP >= 0.2 (20%):  MARGINAL - Acceptable enrichment" >> ${sample_id}_frip.txt
    echo "  FRiP < 0.2 (20%):   FAIL - Poor enrichment" >> ${sample_id}_frip.txt
    echo "" >> ${sample_id}_frip.txt
    
    echo "NOTES:" >> ${sample_id}_frip.txt
    echo "-----" >> ${sample_id}_frip.txt
    echo "- FRiP measures what fraction of reads fall within called peaks" >> ${sample_id}_frip.txt
    echo "- Higher FRiP = better signal-to-noise ratio" >> ${sample_id}_frip.txt
    echo "- ATAC-seq typically has FRiP between 0.2-0.6" >> ${sample_id}_frip.txt
    echo "- Low FRiP may indicate:" >> ${sample_id}_frip.txt
    echo "    * Poor library quality" >> ${sample_id}_frip.txt
    echo "    * Suboptimal peak calling parameters" >> ${sample_id}_frip.txt
    echo "    * High background signal" >> ${sample_id}_frip.txt
    echo "" >> ${sample_id}_frip.txt
    echo "Analysis completed on: \$(date)" >> ${sample_id}_frip.txt
    
    # Generate compact summary for MultiQC
    echo "# FRiP Summary for ${sample_id}" > ${sample_id}_frip_summary.txt
    echo "Sample\tTotal_Reads\tReads_in_Peaks\tFRiP_Score\tFRiP_Percent\tQuality" >> ${sample_id}_frip_summary.txt
    echo "${sample_id}\t\$total_reads\t\$reads_in_peaks\t\$frip\t\${frip_percent}%\t\$quality" >> ${sample_id}_frip_summary.txt
    
    # Log completion
    echo "FRiP calculation completed successfully" >> ${sample_id}_frip.log
    echo "FRiP score: \$frip (\${frip_percent}%) - \$quality" >> ${sample_id}_frip.log
    """

    stub:
    """
    touch ${sample_id}_frip.txt
    touch ${sample_id}_frip_summary.txt
    touch ${sample_id}_frip.log
    """
}
