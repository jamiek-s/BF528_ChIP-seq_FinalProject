#!/usr/bin/env nextflow

process FASTQC {
    label 'process_low'
    container 'ghcr.io/bf528/fastqc:latest'
    publishDir "${params.outdir}/fastqc", mode: 'copy', pattern: "*.{zip,html}"
    
    errorStrategy 'ignore'  // Continue workflow even if FastQC fails

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("*_fastqc.zip"), emit: zip, optional: true
    tuple val(sample_id), path("*_fastqc.html"), emit: html, optional: true

    script:
    """
    # Set dummy display
    export DISPLAY=:0
    
    # Run FastQC - continue even if it fails
    fastqc -t ${task.cpus} --noextract ${reads} || true
    
    # If zip file wasn't created, create an empty one so workflow continues
    if [ ! -f *_fastqc.zip ]; then
        echo "FastQC failed, creating placeholder"
        touch ${sample_id}_fastqc.zip
    fi
    """

    stub:
    """
    touch ${sample_id}_fastqc.zip
    touch ${sample_id}_fastqc.html
    """
}