#!/usr/bin/env nextflow
// ========== main.nf -- Participant (CDKL5) ==========
// Starts from the BAM already aligned with STAR (same method as Panel B) and runs:
//   featureCounts (-s 2, same command as Panel B) -> MultiQC
// FastQC, Trimmomatic, STAR and Qualimap for this sample were run beforehand
// with the same parameters as in the Panel B pipeline (../GSE318601/main.nf).
//
// Usage:
//   nextflow run main.nf --bam /path/to/sample_Aligned.sortedByCoord.out.bam \
//       --gtf Homo_sapiens.GRCh38.111.gtf -w work
// Raw data for this participant are available on request (not in this repository).

nextflow.enable.dsl = 2

// ---- Parameters ---------------------------------------------------------------
params.sample       = "CK043"
params.bam          = null        // required: --bam
params.gtf          = null        // required: --gtf
params.outdir       = "results"
params.strandedness = 2    // featureCounts -s 2, as in Panel A and Panel B

params.extra_logs   = null

// ---- Processes ----------------------------------------------------------------
process FEATURECOUNTS {
    tag "$sample"
    conda "bioconda::subread=2.0.6"
    publishDir "${params.outdir}/counts", mode: "copy"

    input:
    tuple val(sample), path(bam)
    path gtf

    output:
    path "${sample}_featureCounts_counts.txt", emit: counts
    path "${sample}_featureCounts_counts.txt.summary", emit: summary

    script:
    """
    featureCounts -p -t exon -g gene_id \\
        -s ${params.strandedness} \\
        -T ${task.cpus} \\
        -a ${gtf} \\
        -o ${sample}_featureCounts_counts.txt \\
        ${bam}
    """
}

process MULTIQC {
    conda "bioconda::multiqc=1.21"
    publishDir params.outdir, mode: "copy"

    input:
    path '*'

    output:
    path 'multiqc_report.html'
    path 'multiqc_data'

    script:
    """
    multiqc .
    """
}

// ---- Workflow -----------------------------------------------------------------
workflow {
    if (!params.bam || !params.gtf) {
        error "Please provide --bam and --gtf"
    }
    gtf_file = file(params.gtf, checkIfExists: true)
    bam_ch   = Channel.of(tuple(params.sample, file(params.bam, checkIfExists: true)))

    FEATURECOUNTS(bam_ch, gtf_file)

    qc_ch = FEATURECOUNTS.out.summary
    if (params.extra_logs) {
        qc_ch = qc_ch.mix(Channel.of(file(params.extra_logs, checkIfExists: true)))
    }

    MULTIQC(qc_ch.collect())
}
