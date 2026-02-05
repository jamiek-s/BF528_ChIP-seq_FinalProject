// Include your modules here
include {DOWNLOAD_FILE} from './modules/download_file'
include {FASTQC} from './modules/fastqc'
include {BOWTIE2_BUILD} from './modules/bowtie2_build'
include {TRIMMOMATIC} from './modules/trimmomatic'
include {BOWTIE2_ALIGN} from './modules/bowtie2_align'
include {MULTIQC} from './modules/multiqc'
include {SAMTOOLS_SORT} from './modules/samtools_sort'
include {SAMTOOLS_SORT as SAMTOOLS_SORT_FILTERED} from './modules/samtools_sort'  // ADD THIS
include {SAMTOOLS_IDX} from './modules/samtools_idx'
include {SAMTOOLS_IDX as SAMTOOLS_IDX_FILTERED} from './modules/samtools_idx'      // ADD THIS
include {SAMTOOLS_FLAGSTAT} from './modules/samtools_flagstat'
include {REMOVE_MT} from './modules/remove_mt'
include {BAMCOVERAGE} from './modules/deeptools_bamcoverage'
include {MULTIBWSUMMARY} from './modules/deeptools_multibwsummary'
include {PLOTCORRELATION} from './modules/deeptools_plotcorrelation'
include {CREATE_TSS_BED} from './modules/create_tss_bed'
include {COMPUTEMATRIX} from './modules/deeptools_computematrix'
include {TSS_ENRICHMENT} from './modules/tss_enrichment'
include {PLOTPROFILE} from './modules/deeptools_plotprofile'
include {TAGDIR} from './modules/homer_maketagdir'
include {FINDPEAKS} from './modules/homer_findpeaks'
include {POS2BED} from './modules/homer_pos2bed'
include {CALCULATE_FRIP} from './modules/calculate_frip'
include {GETDIFFERENTIALPEAKS} from './modules/homer_getdifferentialpeaks'
include {ANNOTATE} from './modules/homer_annotatepeaks'
include {ANNOTATE as ANNOTATE_DIFF} from './modules/homer_annotatepeaks'  
include {FIND_MOTIFS_GENOME} from './modules/homer_findmotifsgenome'

workflow {

    // ==== CONSTRUCT INITIAL CHANNELS ====
    
    // Read sample sheet with FTP URLs
    Channel.fromPath(params.samplesheet)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, row.ftp) }
        .set { fastq_urls }
    
    // Reference genome and GTF
    Channel.fromPath(params.genome).set { genome_ch }
    Channel.fromPath(params.gtf).set { gtf_ch }
    
    // ==== DOWNLOAD DATA ====
    
    DOWNLOAD_FILE(fastq_urls)
    
    // ==== QUALITY CONTROL ON RAW READS ====
    
    FASTQC(DOWNLOAD_FILE.out.fastqs)
    
    // ==== ADAPTER TRIMMING ====
    
    TRIMMOMATIC(DOWNLOAD_FILE.out.fastqs)
    
    // ==== BUILD BOWTIE2 INDEX ====
    
    BOWTIE2_BUILD(genome_ch)
    
    // ==== ALIGNMENT (SINGLE-END ATAC-SEQ) ====
    
    // Combine trimmed reads with bowtie2 index
    TRIMMOMATIC.out.trimmed_reads
        .combine(BOWTIE2_BUILD.out.index)
        .combine(BOWTIE2_BUILD.out.name)
        .map { sample, trimmed, bt2, name ->
            tuple(sample, trimmed, bt2, name)
        }
        .set { align_input_ch }
    
    BOWTIE2_ALIGN(align_input_ch)
    
    // ==== SORT AND INDEX BAM FILES ====
    
    SAMTOOLS_SORT(BOWTIE2_ALIGN.out.bam)
    SAMTOOLS_IDX(SAMTOOLS_SORT.out.bam)  // CHANGED: added .bam
    
    // Create combined channel of BAM + BAI files
    SAMTOOLS_SORT.out.bam
        .join(SAMTOOLS_IDX.out.bai)  // CHANGED: added .bai
        .map { sample_id, bam, bai -> 
            tuple(sample_id, bam, bai)
        }
        .set { bam_with_index_ch }
    
    // ==== REMOVE MITOCHONDRIAL READS (CRITICAL FOR ATAC-SEQ) ====
    
    REMOVE_MT(bam_with_index_ch)
    
    // ==== RE-SORT AND RE-INDEX FILTERED BAM FILES ====
    
    SAMTOOLS_SORT_FILTERED(REMOVE_MT.out.bam)  // CHANGED: use alias
    SAMTOOLS_IDX_FILTERED(SAMTOOLS_SORT_FILTERED.out.bam)  // CHANGED: use alias
    
    // Create combined channel of filtered BAM + BAI files
    SAMTOOLS_SORT_FILTERED.out.bam
        .join(SAMTOOLS_IDX_FILTERED.out.bai)
        .map { sample_id, bam, bai -> 
            tuple(sample_id, bam, bai)
        }
        .set { filtered_bam_bai_ch }
    
    // ==== ALIGNMENT STATISTICS ====
    
    SAMTOOLS_FLAGSTAT(filtered_bam_bai_ch)
    
    // ==== ATAC-SEQ QC METRIC #1: TSS ENRICHMENT ====
    
    // Create TSS BED file from GTF
    CREATE_TSS_BED(gtf_ch)
    
    // Generate bigWig coverage files
    BAMCOVERAGE(filtered_bam_bai_ch)
    
    // Compute matrix around TSS regions
    COMPUTEMATRIX(BAMCOVERAGE.out, CREATE_TSS_BED.out.tss_bed)
    
    // Calculate TSS enrichment score
    TSS_ENRICHMENT(COMPUTEMATRIX.out.table)
    
    // Plot TSS profile
    PLOTPROFILE(COMPUTEMATRIX.out.matrix)
    
    // ==== SAMPLE CORRELATION (OPTIONAL QC) ====
    
    // Collect all BigWig files for correlation analysis
    ch_bigwig_files = BAMCOVERAGE.out
        .map { sample_id, bigwig_file -> bigwig_file }
        .collect()
    
    MULTIBWSUMMARY(ch_bigwig_files)
    PLOTCORRELATION(MULTIBWSUMMARY.out.npz)
    
    // ==== PEAK CALLING WITH HOMER (SINGLE-END MODE) ====
    
    // Create HOMER tag directories (single-end mode)
    TAGDIR(filtered_bam_bai_ch)
    
    // Call peaks on each sample
    FINDPEAKS(TAGDIR.out.tagdir)
    
    // Convert HOMER peaks to BED format
    POS2BED(FINDPEAKS.out.peaks)
    
    // ==== ATAC-SEQ QC METRIC #2: FRiP SCORE ====
    
    // Combine BAM+BAI with corresponding BED files for FRiP calculation
    filtered_bam_bai_ch
        .join(POS2BED.out.bed)
        .map { sample_id, bam, bai, bed ->
            tuple(sample_id, bam, bai, bed)
        }
        .set { frip_input_ch }
    
    CALCULATE_FRIP(frip_input_ch)
    
    // ==== DIFFERENTIAL ACCESSIBILITY ANALYSIS (WT vs KO) ====
    
    // Collect all WT tag directories
    wt_tagdirs = TAGDIR.out.tagdir
        .filter { sample_id, tagdir -> sample_id.contains('WT') }
        .map { sample_id, tagdir -> tagdir }
        .collect()
    
    // Collect all KO tag directories  
    ko_tagdirs = TAGDIR.out.tagdir
        .filter { sample_id, tagdir -> sample_id.contains('KO') }
        .map { sample_id, tagdir -> tagdir }
        .collect()
    
    // Get first WT peak file (use any WT sample's peaks as the reference)
    wt_peaks = FINDPEAKS.out.peaks
        .filter { sample_id, peaks -> sample_id.contains('WT') }
        .map { sample_id, peaks -> peaks }
        .first()
    
    // Create channel with explicit tuple structure
    // Using toList() ensures the directories are passed as a single list argument
    differential_input_ch = wt_peaks
        .combine(wt_tagdirs.map { dirs -> [dirs] })
        .combine(ko_tagdirs.map { dirs -> [dirs] })
        .map { peaks, wt_list_wrapped, ko_list_wrapped ->
            tuple("WT_vs_KO", peaks, wt_list_wrapped[0], ko_list_wrapped[0])
        }
    
    GETDIFFERENTIALPEAKS(differential_input_ch)
    
    // ==== PEAK ANNOTATION ====

    // Annotate all peaks from each sample
    FINDPEAKS.out.peaks
        .combine(genome_ch)
        .combine(gtf_ch)
        .set { annotate_all_peaks_ch }

    ANNOTATE(annotate_all_peaks_ch)  // First use - keep as ANNOTATE

    // Annotate differential peaks
    GETDIFFERENTIALPEAKS.out.diff_peaks
        .combine(genome_ch)
        .combine(gtf_ch)
        .map { comparison, peaks, genome, gtf ->
            tuple(comparison, peaks, genome, gtf)
        }
        .set { annotate_diff_peaks_ch }

    ANNOTATE_DIFF(annotate_diff_peaks_ch)  // CHANGE THIS: use ANNOTATE_DIFF alias
    
    // ==== MOTIF ENRICHMENT ANALYSIS ====
    
    // Find motifs in differential peaks
    // Need to keep the comparison name and add genome to create proper tuple
    GETDIFFERENTIALPEAKS.out.diff_peaks
        .combine(genome_ch)
        .map { comparison, peaks, genome ->
            tuple(comparison, peaks, genome)
        }
        .set { motif_input_ch }
    
    FIND_MOTIFS_GENOME(motif_input_ch)

    
   // ==== AGGREGATE QC REPORTS WITH MULTIQC ====
    
    // Collect FastQC results
    fastqc_files = FASTQC.out.zip
        .map { sample, file -> file }
        .collect()
    
    // Collect Trimmomatic logs
    trimmomatic_files = TRIMMOMATIC.out.trim_logs
        .collect()
    
    // Collect samtools flagstat results
    flagstat_files = SAMTOOLS_FLAGSTAT.out.flagstat
        .map { sample, file -> file }
        .collect()
    
    // Collect TSS enrichment summary files (not the main report)
    tss_files = TSS_ENRICHMENT.out.tss_summary
        .collect()
    
    // Collect FRiP summary files (not the main report)
    frip_files = CALCULATE_FRIP.out.frip_summary
        .collect()
    
    // Combine all QC files for MultiQC
    all_qc_files = fastqc_files
        .concat(trimmomatic_files, flagstat_files, tss_files, frip_files)
        .collect()
        .map { it.flatten() }
    
    MULTIQC(all_qc_files)
}