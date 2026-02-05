#!/usr/bin/env nextflow

process CREATE_TSS_BED {
    label 'process_low'
    container 'ghcr.io/bf528/homer_samtools:latest'
    publishDir "${params.outdir}/reference", mode: 'copy'

    input:
    path(gtf)

    output:
    path("tss.bed"), emit: tss_bed
    path("tss_stats.txt"), emit: stats
    path("create_tss.log"), emit: log

    script:
    """
    echo "Starting TSS extraction from GTF file..." > create_tss.log
    echo "Input GTF: ${gtf}" >> create_tss.log
    echo "" >> create_tss.log
    
    # Extract TSS positions from GTF file
    # For genes on + strand: TSS = start position
    # For genes on - strand: TSS = end position
    echo "Extracting TSS coordinates..." >> create_tss.log
    
    awk 'BEGIN{OFS="\\t"} \$3 == "transcript" {
        gene_id = ""
        gene_name = ""
        transcript_id = ""
    
        # Extract gene and transcript IDs from attributes
        for(i=9; i<=NF; i++) {
            if(\$i ~ /gene_id/) {
                gene_id = \$(i+1)
                gsub(/[";]/, "", gene_id)
            }
            if(\$i ~ /gene_name/) {
                gene_name = \$(i+1)
                gsub(/[";]/, "", gene_name)
            }
            if(\$i ~ /transcript_id/) {
                transcript_id = \$(i+1)
                gsub(/[";]/, "", transcript_id)
            }
        }
    
        # Create TSS BED entry
        if(\$7 == "+") {
            # Plus strand: TSS is at start
            print \$1, \$4-1, \$4, gene_name ":" gene_id ":" transcript_id, ".", \$7
        } else if(\$7 == "-") {
            # Minus strand: TSS is at end
            print \$1, \$5-1, \$5, gene_name ":" gene_id ":" transcript_id, ".", \$7
        }
    }' ${gtf} | sort -k1,1 -k2,2n | uniq > tss_raw.bed
    
    echo "Raw TSS sites extracted: \$(wc -l < tss_raw.bed)" >> create_tss.log
    echo "" >> create_tss.log
    
    # Remove entries with missing chromosome names or invalid coordinates
    echo "Filtering valid TSS entries..." >> create_tss.log
    awk 'BEGIN{OFS="\\t"} \$1 !~ /^#/ && \$1 != "" && \$2 >= 0 && \$3 > \$2' tss_raw.bed > tss.bed
    
    echo "Valid TSS sites after filtering: \$(wc -l < tss.bed)" >> create_tss.log
    echo "" >> create_tss.log
    
    # Count TSS per chromosome
    echo "TSS distribution by chromosome:" >> create_tss.log
    cut -f1 tss.bed | sort | uniq -c | sort -rn >> create_tss.log
    echo "" >> create_tss.log
    
    # Count TSS per strand
    echo "TSS distribution by strand:" >> create_tss.log
    cut -f6 tss.bed | sort | uniq -c >> create_tss.log
    echo "" >> create_tss.log
    
    # Generate comprehensive statistics
    echo "==================================================================" > tss_stats.txt
    echo "TSS (Transcription Start Site) Extraction Statistics" >> tss_stats.txt
    echo "==================================================================" >> tss_stats.txt
    echo "" >> tss_stats.txt
    echo "INPUT FILE:" >> tss_stats.txt
    echo "----------" >> tss_stats.txt
    echo "GTF file: ${gtf}" >> tss_stats.txt
    echo "" >> tss_stats.txt
    
    echo "EXTRACTION RESULTS:" >> tss_stats.txt
    echo "------------------" >> tss_stats.txt
    echo "Total transcripts in GTF: \$(grep -c '\\ttranscript\\t' ${gtf} || echo 0)" >> tss_stats.txt
    echo "TSS sites extracted:      \$(wc -l < tss_raw.bed)" >> tss_stats.txt
    echo "Valid TSS sites:          \$(wc -l < tss.bed)" >> tss_stats.txt
    echo "Unique TSS positions:     \$(cut -f1-3 tss.bed | sort -u | wc -l)" >> tss_stats.txt
    echo "" >> tss_stats.txt
    
    echo "STRAND DISTRIBUTION:" >> tss_stats.txt
    echo "-------------------" >> tss_stats.txt
    plus_count=\$(awk '\$6 == "+"' tss.bed | wc -l)
    minus_count=\$(awk '\$6 == "-"' tss.bed | wc -l)
    echo "Plus strand (+):  \$plus_count" >> tss_stats.txt
    echo "Minus strand (-): \$minus_count" >> tss_stats.txt
    echo "" >> tss_stats.txt
    
    echo "CHROMOSOME DISTRIBUTION (top 10):" >> tss_stats.txt
    echo "--------------------------------" >> tss_stats.txt
    cut -f1 tss.bed | sort | uniq -c | sort -rn | head -10 | awk '{printf "%-15s %d\\n", \$2, \$1}' >> tss_stats.txt
    echo "" >> tss_stats.txt
    
    echo "BED FORMAT:" >> tss_stats.txt
    echo "----------" >> tss_stats.txt
    echo "Column 1: Chromosome" >> tss_stats.txt
    echo "Column 2: TSS start (0-based)" >> tss_stats.txt
    echo "Column 3: TSS end (1-based, single nucleotide)" >> tss_stats.txt
    echo "Column 4: Gene name:Gene ID:Transcript ID" >> tss_stats.txt
    echo "Column 5: Score (unused, set to '.')" >> tss_stats.txt
    echo "Column 6: Strand (+/-)" >> tss_stats.txt
    echo "" >> tss_stats.txt
    
    echo "EXAMPLE ENTRIES:" >> tss_stats.txt
    echo "---------------" >> tss_stats.txt
    head -5 tss.bed >> tss_stats.txt
    echo "" >> tss_stats.txt
    
    echo "OUTPUT FILES:" >> tss_stats.txt
    echo "------------" >> tss_stats.txt
    echo "TSS BED file: tss.bed" >> tss_stats.txt
    echo "Statistics:   tss_stats.txt" >> tss_stats.txt
    echo "Log file:     create_tss.log" >> tss_stats.txt
    echo "" >> tss_stats.txt
    
    echo "USAGE:" >> tss_stats.txt
    echo "-----" >> tss_stats.txt
    echo "This TSS BED file can be used with:" >> tss_stats.txt
    echo "- deepTools computeMatrix (for TSS enrichment)" >> tss_stats.txt
    echo "- deepTools plotProfile/plotHeatmap (for TSS visualization)" >> tss_stats.txt
    echo "- bedtools intersect (for overlap analysis)" >> tss_stats.txt
    echo "" >> tss_stats.txt
    echo "TSS extraction completed on: \$(date)" >> tss_stats.txt
    
    # Validate output
    if [ ! -s tss.bed ]; then
        echo "ERROR: tss.bed is empty!" >> create_tss.log
        echo "Check GTF format and transcript annotations" >> create_tss.log
        exit 1
    fi
    
    echo "" >> create_tss.log
    echo "TSS extraction completed successfully" >> create_tss.log
    echo "Total TSS sites: \$(wc -l < tss.bed)" >> create_tss.log
    echo "Output saved to: tss.bed" >> create_tss.log
    """

    stub:
    """
    touch tss.bed
    touch tss_stats.txt
    touch create_tss.log
    """
}