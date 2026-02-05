#!/usr/bin/env nextflow

process GETDIFFERENTIALPEAKS {
    label 'process_medium'
    container 'ghcr.io/bf528/homer_samtools:latest'
    publishDir "${params.outdir}/differential", mode: 'copy'

    input:
    tuple val(comparison_name), path(peaks), path(wt_tagdirs), path(ko_tagdirs)

    output:
    tuple val(comparison_name), path("${comparison_name}_differential_peaks.txt"), emit: diff_peaks
    path("${comparison_name}_differential_stats.txt"), emit: stats
    path("${comparison_name}_getDifferentialPeaks.log"), emit: log

    script:
    """
    echo "Starting differential accessibility analysis: ${comparison_name}" > ${comparison_name}_getDifferentialPeaks.log
    echo "Peak file: $peaks" >> ${comparison_name}_getDifferentialPeaks.log
    echo "WT tag directories: ${wt_tagdirs}" >> ${comparison_name}_getDifferentialPeaks.log
    echo "KO tag directories: ${ko_tagdirs}" >> ${comparison_name}_getDifferentialPeaks.log
    echo "" >> ${comparison_name}_getDifferentialPeaks.log
    
    # Run getDifferentialPeaks
    # Format: getDifferentialPeaks <peak file> <target tag dirs> <background tag dirs>
    # Target (WT) vs Background (KO)
    getDifferentialPeaks \\
        $peaks \\
        ${wt_tagdirs} \\
        ${ko_tagdirs} \\
        > ${comparison_name}_differential_peaks.txt \\
        2>> ${comparison_name}_getDifferentialPeaks.log
    
    # Generate comprehensive statistics
    echo "==================================================================" > ${comparison_name}_differential_stats.txt
    echo "Differential Accessibility Analysis: ${comparison_name}" >> ${comparison_name}_differential_stats.txt
    echo "==================================================================" >> ${comparison_name}_differential_stats.txt
    echo "" >> ${comparison_name}_differential_stats.txt
    echo "COMPARISON DETAILS:" >> ${comparison_name}_differential_stats.txt
    echo "------------------" >> ${comparison_name}_differential_stats.txt
    echo "Target (WT) samples: ${wt_tagdirs}" >> ${comparison_name}_differential_stats.txt
    echo "Background (KO) samples: ${ko_tagdirs}" >> ${comparison_name}_differential_stats.txt
    echo "Peak file used: $peaks" >> ${comparison_name}_differential_stats.txt
    echo "" >> ${comparison_name}_differential_stats.txt
    
    echo "RESULTS SUMMARY:" >> ${comparison_name}_differential_stats.txt
    echo "---------------" >> ${comparison_name}_differential_stats.txt
    
    # Total peaks analyzed
    total_peaks=\$(tail -n +2 ${comparison_name}_differential_peaks.txt | wc -l)
    echo "Total peaks analyzed: \$total_peaks" >> ${comparison_name}_differential_stats.txt
    
    # Significant peaks (FDR < 0.05)
    sig_up=\$(awk 'NR>1 && \$12 < 0.05 && \$11 > 0' ${comparison_name}_differential_peaks.txt | wc -l)
    sig_down=\$(awk 'NR>1 && \$12 < 0.05 && \$11 < 0' ${comparison_name}_differential_peaks.txt | wc -l)
    total_sig=\$((sig_up + sig_down))
    
    echo "" >> ${comparison_name}_differential_stats.txt
    echo "Significantly differential peaks (FDR < 0.05):" >> ${comparison_name}_differential_stats.txt
    echo "  More accessible in WT: \$sig_up" >> ${comparison_name}_differential_stats.txt
    echo "  More accessible in KO: \$sig_down" >> ${comparison_name}_differential_stats.txt
    echo "  Total differential: \$total_sig" >> ${comparison_name}_differential_stats.txt
    
    # Additional stringency levels
    sig_up_001=\$(awk 'NR>1 && \$12 < 0.01 && \$11 > 0' ${comparison_name}_differential_peaks.txt | wc -l)
    sig_down_001=\$(awk 'NR>1 && \$12 < 0.01 && \$11 < 0' ${comparison_name}_differential_peaks.txt | wc -l)
    
    echo "" >> ${comparison_name}_differential_stats.txt
    echo "Highly significant peaks (FDR < 0.01):" >> ${comparison_name}_differential_stats.txt
    echo "  More accessible in WT: \$sig_up_001" >> ${comparison_name}_differential_stats.txt
    echo "  More accessible in KO: \$sig_down_001" >> ${comparison_name}_differential_stats.txt
    
    # Fold change distribution
    echo "" >> ${comparison_name}_differential_stats.txt
    echo "FOLD CHANGE DISTRIBUTION (significant peaks):" >> ${comparison_name}_differential_stats.txt
    echo "---------------------------------------------" >> ${comparison_name}_differential_stats.txt
    
    fc_2x=\$(awk 'NR>1 && \$12 < 0.05 && (\$11 > 1 || \$11 < -1)' ${comparison_name}_differential_peaks.txt | wc -l)
    fc_3x=\$(awk 'NR>1 && \$12 < 0.05 && (\$11 > 1.585 || \$11 < -1.585)' ${comparison_name}_differential_peaks.txt | wc -l)
    fc_4x=\$(awk 'NR>1 && \$12 < 0.05 && (\$11 > 2 || \$11 < -2)' ${comparison_name}_differential_peaks.txt | wc -l)
    
    echo "  |Fold Change| > 2x: \$fc_2x peaks" >> ${comparison_name}_differential_stats.txt
    echo "  |Fold Change| > 3x: \$fc_3x peaks" >> ${comparison_name}_differential_stats.txt
    echo "  |Fold Change| > 4x: \$fc_4x peaks" >> ${comparison_name}_differential_stats.txt
    
    echo "" >> ${comparison_name}_differential_stats.txt
    echo "OUTPUT FILES:" >> ${comparison_name}_differential_stats.txt
    echo "------------" >> ${comparison_name}_differential_stats.txt
    echo "Differential peaks: ${comparison_name}_differential_peaks.txt" >> ${comparison_name}_differential_stats.txt
    echo "Statistics summary: ${comparison_name}_differential_stats.txt" >> ${comparison_name}_differential_stats.txt
    echo "Log file: ${comparison_name}_getDifferentialPeaks.log" >> ${comparison_name}_differential_stats.txt
    echo "" >> ${comparison_name}_differential_stats.txt
    echo "Analysis completed on: \$(date)" >> ${comparison_name}_differential_stats.txt
    echo "" >> ${comparison_name}_differential_stats.txt
    echo "INTERPRETATION:" >> ${comparison_name}_differential_stats.txt
    echo "--------------" >> ${comparison_name}_differential_stats.txt
    echo "Positive fold change = More accessible in WT (target)" >> ${comparison_name}_differential_stats.txt
    echo "Negative fold change = More accessible in KO (background)" >> ${comparison_name}_differential_stats.txt
    echo "FDR < 0.05 = Statistically significant difference" >> ${comparison_name}_differential_stats.txt
    
    # Log completion
    echo "" >> ${comparison_name}_getDifferentialPeaks.log
    echo "Differential analysis completed successfully" >> ${comparison_name}_getDifferentialPeaks.log
    echo "Found \$total_sig significantly differential peaks (FDR < 0.05)" >> ${comparison_name}_getDifferentialPeaks.log
    echo "  WT > KO: \$sig_up peaks" >> ${comparison_name}_getDifferentialPeaks.log
    echo "  KO > WT: \$sig_down peaks" >> ${comparison_name}_getDifferentialPeaks.log
    """

    stub:
    """
    touch ${comparison_name}_differential_peaks.txt
    touch ${comparison_name}_differential_stats.txt
    touch ${comparison_name}_getDifferentialPeaks.log
    """
}