#!/usr/bin/env nextflow
// ========== main.nf ==========
// Panel B reprocessing (GSE318601) -- same method as Participant 1 / Panel A:
// FastQC -> Trimmomatic -> STAR -> featureCounts (-s 2), plus MultiQC.

nextflow.enable.dsl = 2

// ---- Parameters ---------------------------------------------------------------
// Usage:
//   nextflow run main.nf --base_dir /path/to/GSE318601_reprocessing \
//       --fasta GRCh38.primary_assembly.genome.fa \
//       --gtf Homo_sapiens.GRCh38.111.gtf
// Reference used: GRCh38 primary assembly FASTA + Homo_sapiens.GRCh38.111 GTF.
params.base_dir       = "."
params.data_dir       = "${params.base_dir}/data"
params.outdir         = "${params.base_dir}/results"
params.fasta          = null   // required: --fasta
params.gtf            = null   // required: --gtf
params.star_index_dir = "${params.outdir}/star_index"
params.strandedness   = 2    // featureCounts -s 2, as in Panel A

// STAR index: if you already have one (same STAR 2.7.11b and same GTF), pass
// --star_index /path/to/star_index and STAR_INDEX is skipped.
params.star_index     = null
// Lower RAM when building the index: 1 = default (~30 GB), 2 = ~20 GB, 3 = ~15 GB.
params.sa_sparse_d    = 3

// true = skip FastQC/Trimmomatic and use results/trimmed + results/fastqc
params.use_published_trimmed = true

// GSM -> SRR (checked against runinfo.csv; SRR order is reversed vs GSM)
params.pairs = [
    GSM9498150: "SRR37129067",
    GSM9498151: "SRR37129066",
    GSM9498152: "SRR37129065",
    GSM9498153: "SRR37129064",
    GSM9498154: "SRR37129063",
    GSM9498155: "SRR37129062",
    GSM9498156: "SRR37129061",
    GSM9498157: "SRR37129060"
]

// ---- Processes ----------------------------------------------------------------
process FASTQC {
    tag "$sample"
    conda "bioconda::fastqc=0.11.9"
    publishDir "${params.outdir}/fastqc", mode: "copy"

    input:
    tuple val(sample), path(reads)

    output:
    path "*_fastqc.{zip,html}"

    script:
    """
    fastqc --threads ${task.cpus} ${reads}
    """
}

process TRIMMOMATIC {
    tag "$sample"
    conda "bioconda::trimmomatic=0.39"
    publishDir "${params.outdir}/trimmed", mode: "copy", pattern: "*_trimmed_*P.fastq.gz"
    publishDir "${params.outdir}/trimmed/logs", mode: "copy", pattern: "*.log"

    input:
    tuple val(sample), path(reads)

    output:
    tuple val(sample), path("${sample}_trimmed_1P.fastq.gz"), path("${sample}_trimmed_2P.fastq.gz"), emit: paired
    path "${sample}_trimmomatic.log", emit: log

    script:
    """
    ADAPTERS=\$(find \$CONDA_PREFIX -name TruSeq3-PE.fa | head -n1)

    trimmomatic PE -threads ${task.cpus} \\
        ${reads[0]} ${reads[1]} \\
        ${sample}_trimmed_1P.fastq.gz ${sample}_trimmed_1U.fastq.gz \\
        ${sample}_trimmed_2P.fastq.gz ${sample}_trimmed_2U.fastq.gz \\
        ILLUMINACLIP:\$ADAPTERS:2:30:10 \\
        LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36 \\
        2> ${sample}_trimmomatic.log
    """
}

process STAR_INDEX {
    tag "$fasta.simpleName"
    conda "bioconda::star=2.7.11b"
    publishDir params.star_index_dir, mode: "copy"

    input:
    path fasta
    path gtf

    output:
    path "star_index"

    script:
    """
    mkdir -p star_index
    STAR --runMode genomeGenerate \\
        --genomeDir star_index \\
        --genomeFastaFiles ${fasta} \\
        --sjdbGTFfile ${gtf} \\
        --sjdbOverhang 100 \\
        --genomeSAsparseD ${params.sa_sparse_d} \\
        --limitGenomeGenerateRAM 14000000000 \\
        --runThreadN ${task.cpus}
    """
}

process STAR_ALIGN {
    tag "$sample"
    conda "bioconda::star=2.7.11b"
    publishDir "${params.outdir}/star", mode: "copy"

    input:
    tuple val(sample), path(fq1), path(fq2)
    path index

    output:
    tuple val(sample), path("${sample}_Aligned.sortedByCoord.out.bam"), emit: bam
    path "${sample}_Log.final.out", emit: log

    script:
    """
    STAR --runMode alignReads \\
        --genomeDir ${index} \\
        --readFilesIn ${fq1} ${fq2} \\
        --readFilesCommand zcat \\
        --outSAMtype BAM SortedByCoordinate \\
        --outFileNamePrefix ${sample}_ \\
        --runThreadN ${task.cpus}
    """
}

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
    if (!params.fasta || !params.gtf) {
        error "Please provide --fasta and --gtf"
    }
    fasta_file = file(params.fasta, checkIfExists: true)
    gtf_file   = file(params.gtf,   checkIfExists: true)

    if (params.use_published_trimmed) {
        // FastQC and Trimmomatic already ran: reuse results/trimmed and results/fastqc
        trimmed_ch = Channel
            .fromList(params.pairs.collect { gsm, srr -> gsm })
            .map { gsm ->
                tuple(gsm,
                    file("${params.outdir}/trimmed/${gsm}_trimmed_1P.fastq.gz", checkIfExists: true),
                    file("${params.outdir}/trimmed/${gsm}_trimmed_2P.fastq.gz", checkIfExists: true))
            }
        qc_ch = Channel.fromPath("${params.outdir}/fastqc/*_fastqc.zip")
            .mix(Channel.fromPath("${params.outdir}/trimmed/logs/*.log"))
    } else {
        // checkIfExists stops the run if any of the 16 FASTQ is missing
        read_pairs_ch = Channel
            .fromList(params.pairs.collect { gsm, srr -> tuple(gsm, srr) })
            .map { gsm, srr ->
                tuple(gsm, [
                    file("${params.data_dir}/${srr}_1.fastq.gz", checkIfExists: true),
                    file("${params.data_dir}/${srr}_2.fastq.gz", checkIfExists: true)
                ])
            }
        FASTQC(read_pairs_ch)
        TRIMMOMATIC(read_pairs_ch)
        trimmed_ch = TRIMMOMATIC.out.paired
        qc_ch      = FASTQC.out.mix(TRIMMOMATIC.out.log)
    }

    if (params.star_index) {
        star_index_ch = file(params.star_index, checkIfExists: true)
    } else {
        STAR_INDEX(fasta_file, gtf_file)
        star_index_ch = STAR_INDEX.out
    }
    STAR_ALIGN(trimmed_ch, star_index_ch)
    FEATURECOUNTS(STAR_ALIGN.out.bam, gtf_file)

    MULTIQC(
        qc_ch
            .mix(STAR_ALIGN.out.log, FEATURECOUNTS.out.summary)
            .collect()
    )
}