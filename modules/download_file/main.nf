#!/usr/bin/env nextflow

process DOWNLOAD_FILE {

    input:
    tuple val(sample_id), val(url)

    output:
    tuple val(sample_id), path("${sample_id}.fastq.gz"), emit: fastqs

    script:
    """
    wget -O ${sample_id}.fastq.gz ${url}
    """
}
    
