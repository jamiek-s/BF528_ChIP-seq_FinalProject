#!/usr/bin/env nextflow

process TSS_ENRICHMENT {
    label 'process_single'
    container 'ghcr.io/bf528/deeptools:latest'
    publishDir "${params.outdir}/tss_enrichment", mode: 'copy'

    input:
    tuple val(sample_id), path(matrix_file)

    output:
    tuple val(sample_id), path("${sample_id}_tss_enrichment.txt"), emit: tss_score
    path("${sample_id}_tss_enrichment_summary.txt"), emit: tss_summary
    path("${sample_id}_tss_enrichment.log"), emit: log

    script:
    """
    #!/usr/bin/env python3
    
    import numpy as np
    import sys
    
    # Setup logging
    log_file = open("${sample_id}_tss_enrichment.log", "w")
    
    def log(message):
        print(message)
        log_file.write(message + "\\n")
    
    log("Starting TSS enrichment calculation for ${sample_id}...")
    log("Matrix file: ${matrix_file}")
    log("")
    
    try:
        # Load matrix data - skip all comment/header lines starting with # or @
        log("Loading matrix data...")
        # Find first data line and read from there
        with open("${matrix_file}", 'r') as f:
            skip_lines = 0
            for line in f:
                if line.startswith('#') or line.startswith('@') or 'bins' in line or 'genes' in line:
                    skip_lines += 1
                else:
                    break
        
        log(f"Skipping {skip_lines} header lines")
        
        # Load numeric data only (skip first column if it contains labels)
        raw_data = np.loadtxt("${matrix_file}", skiprows=skip_lines)
        
        # If first column is not numeric data (contains row IDs), skip it
        if raw_data.shape[1] > 400:  # Expecting ~400 bins for ±2kb around TSS
            data = raw_data[:, 1:]  # Skip first column (row labels)
            log("Removed first column (row labels)")
        else:
            data = raw_data
    
        # Get matrix dimensions
        n_regions = data.shape[0]
        n_bins = data.shape[1]
    
        log(f"Matrix dimensions: {n_regions} TSS regions x {n_bins} bins")
        log("")
    
        # Calculate center position (TSS is at center of matrix)
        center = int(n_bins / 2)
        log(f"Center bin (TSS position): {center}")
    
        # Define windows for TSS and flanking regions
        # TSS window: ±50bp around TSS (assuming 10bp bins = 5 bins on each side)
        tss_window = 5
        tss_start = center - tss_window
        tss_end = center + tss_window
    
        log(f"TSS window: bins {tss_start} to {tss_end} (±50bp)")
    
        # Flanking regions: far from TSS (first and last 10 bins = ±1900-2000bp)
        flank_window = 10
    
        log(f"Flanking window: first and last {flank_window} bins (±1900-2000bp)")
        log("")
    
        # Calculate mean signal in TSS region
        tss_signal = np.mean(data[:, tss_start:tss_end])
        log(f"Mean signal at TSS (±50bp): {tss_signal:.6f}")
    
        # Calculate mean signal in flanking regions
        flank_start_signal = np.mean(data[:, 0:flank_window])
        flank_end_signal = np.mean(data[:, -flank_window:])
        flank_signal = (flank_start_signal + flank_end_signal) / 2
    
        log(f"Mean signal at upstream flank: {flank_start_signal:.6f}")
        log(f"Mean signal at downstream flank: {flank_end_signal:.6f}")
        log(f"Mean signal at flanking regions: {flank_signal:.6f}")
        log("")
    
        # Calculate TSS enrichment score
        if flank_signal > 0:
            enrichment = tss_signal / flank_signal
            log(f"TSS Enrichment Score: {enrichment:.4f}")
        else:
            enrichment = 0
            log("WARNING: Flanking signal is zero - cannot calculate enrichment")
            log("TSS Enrichment Score: 0.0000 (invalid)")
    
        log("")
    
        # Determine quality rating
        if enrichment >= 7:
            quality = "PASS"
            interpretation = "Good enrichment at TSS - high-quality ATAC-seq"
        elif enrichment >= 5:
            quality = "MARGINAL"
            interpretation = "Acceptable enrichment at TSS"
        else:
            quality = "FAIL"
            interpretation = "Poor enrichment at TSS - check library quality"
    
        log(f"Quality rating: {quality}")
        log(f"Interpretation: {interpretation}")
    
    except Exception as e:
        log(f"ERROR: {str(e)}")
        sys.exit(1)
    
    # Generate detailed report
    with open("${sample_id}_tss_enrichment.txt", "w") as f:
        f.write("=" * 70 + "\\n")
        f.write("TSS Enrichment Analysis: ${sample_id}\\n")
        f.write("=" * 70 + "\\n")
        f.write("\\n")
    
        f.write("INPUT FILE:\\n")
        f.write("-" * 70 + "\\n")
        f.write(f"Matrix file: ${matrix_file}\\n")
        f.write("\\n")
    
        f.write("MATRIX INFORMATION:\\n")
        f.write("-" * 70 + "\\n")
        f.write(f"Number of TSS regions: {n_regions:,}\\n")
        f.write(f"Number of bins: {n_bins}\\n")
        f.write(f"Bin size: 10 bp\\n")
        f.write(f"Region analyzed: ±2000 bp around TSS\\n")
        f.write("\\n")
    
        f.write("CALCULATION DETAILS:\\n")
        f.write("-" * 70 + "\\n")
        f.write(f"TSS region (±50bp):         bins {tss_start}-{tss_end}\\n")
        f.write(f"Flanking regions:            bins 0-{flank_window-1} and {n_bins-flank_window}-{n_bins-1}\\n")
        f.write(f"                             (±1900-2000bp from TSS)\\n")
        f.write("\\n")
    
        f.write("SIGNAL MEASUREMENTS:\\n")
        f.write("-" * 70 + "\\n")
        f.write(f"Mean signal at TSS (±50bp):        {tss_signal:.6f}\\n")
        f.write(f"Mean signal at upstream flank:     {flank_start_signal:.6f}\\n")
        f.write(f"Mean signal at downstream flank:   {flank_end_signal:.6f}\\n")
        f.write(f"Mean signal at flanking regions:   {flank_signal:.6f}\\n")
        f.write("\\n")
    
        f.write("RESULTS:\\n")
        f.write("-" * 70 + "\\n")
        f.write(f"TSS Enrichment Score: {enrichment:.4f}\\n")
        f.write("\\n")
    
        f.write("QUALITY ASSESSMENT:\\n")
        f.write("-" * 70 + "\\n")
        f.write(f"Quality rating: {quality}\\n")
        f.write(f"Interpretation: {interpretation}\\n")
        f.write("\\n")
    
        f.write("EXPECTED RANGES FOR ATAC-SEQ:\\n")
        f.write("-" * 70 + "\\n")
        f.write("  TSS Enrichment >= 7:  PASS - Good enrichment\\n")
        f.write("  TSS Enrichment >= 5:  MARGINAL - Acceptable enrichment\\n")
        f.write("  TSS Enrichment < 5:   FAIL - Poor enrichment\\n")
        f.write("\\n")
    
        f.write("NOTES:\\n")
        f.write("-" * 70 + "\\n")
        f.write("- TSS enrichment measures signal concentration at gene start sites\\n")
        f.write("- Higher scores indicate better targeting to regulatory regions\\n")
        f.write("- Good ATAC-seq typically shows TSS enrichment > 7\\n")
        f.write("- Low enrichment may indicate:\\n")
        f.write("    * Poor library quality\\n")
        f.write("    * Degraded chromatin\\n")
        f.write("    * Suboptimal Tn5 transposition\\n")
        f.write("    * High mitochondrial contamination\\n")
        f.write("\\n")
    
        import datetime
        f.write(f"Analysis completed on: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\\n")
    
    # Generate compact summary for MultiQC
    with open("${sample_id}_tss_enrichment_summary.txt", "w") as f:
        f.write("# TSS Enrichment Summary\\n")
        f.write(f"Sample\\tTSS_Regions\\tTSS_Signal\\tFlank_Signal\\tEnrichment\\tQuality\\n")
        f.write(f"${sample_id}\\t{n_regions}\\t{tss_signal:.6f}\\t{flank_signal:.6f}\\t{enrichment:.4f}\\t{quality}\\n")
    
    log("")
    log("TSS enrichment calculation completed successfully")
    log(f"Results saved to: ${sample_id}_tss_enrichment.txt")
    log(f"Summary saved to: ${sample_id}_tss_enrichment_summary.txt")
    
    log_file.close()
    """

    stub:
    """
    touch ${sample_id}_tss_enrichment.txt
    touch ${sample_id}_tss_enrichment_summary.txt
    touch ${sample_id}_tss_enrichment.log
    """
}
