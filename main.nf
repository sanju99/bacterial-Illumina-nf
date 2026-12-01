nextflow.enable.dsl=2

params.outdir = "${projectDir}/results"
params.reference = "${projectDir}/references/GCF_000006945.2_ASM694v2_genomic.fna"
params.kraken_db = "${projectDir}/references/kraken2_db"
params.taxid = 590 // Salmonella genus


process FASTQC {

    tag "$sample"

    publishDir { "${params.outdir}/${sample}/fastqc" }, mode: 'copy'

    input:
    tuple val(sample), path(read1), path(read2)

    output:
    tuple val(sample), path("*html"), path("*zip")

    script:
    """
    fastqc ${read1} ${read2}
    """
}


process FASTP {

    tag "$sample"

    publishDir { "${params.outdir}/${sample}/fastp" }, mode: 'copy'

    input:
    tuple val(sample), path(read1), path(read2)

    output:
    tuple val(sample),
      path("${sample}_R1.trim.fastq.gz"),
      path("${sample}_R2.trim.fastq.gz"),
      path("${sample}.html"),
      path("${sample}.json"),
      emit: trimmed_reads

    script:
    """
    fastp \
      -i ${read1} \
      -I ${read2} \
      -o ${sample}_R1.trim.fastq.gz \
      -O ${sample}_R2.trim.fastq.gz \
      --detect_adapter_for_pe \
      --thread ${task.cpus} \
      -h ${sample}.html \
      -j ${sample}.json
    """
}


process KRAKEN2 {

    tag "$sample"

    publishDir { "${params.outdir}/${sample}/kraken2" }, mode: 'copy'

    input:
    tuple val(sample), path(read1), path(read2)

    output:
    tuple val(sample),
      path("${sample}.kraken.classifications.gz"),
      path("${sample}.report"),
      emit: kraken_files

    script:
    """
    kraken2 \
      --db ${params.kraken_db} \
      --paired \
      --threads ${task.cpus} \
      --report ${sample}.report \
      --output ${sample}.kraken.classifications \
      ${read1} ${read2}

    # big file, so gzip it
    gzip -c ${sample}.kraken.classifications > ${sample}.kraken.classifications.gz
    """
}


process EXTRACT_KRAKEN_READ_NAMES {

    tag "$sample"

    // don't publish the extracted file because it will be compressed in the next process, and only that should be published
    publishDir(
        { "${params.outdir}/${sample}/kraken2" },
        mode: 'copy',
        pattern: "*.unclassified.txt"
    )

    input:
    tuple val(sample), path(classifications), path(report)
    
    output:
    tuple val(sample), path("${sample}.unclassified.txt"), path("${sample}.extracted.txt"), emit: names

    script:
    """
    python ${projectDir}/scripts/extract_kraken_read_names.py \
            -t ${params.taxid} \
            -d ${params.kraken_db} \
            -i ${classifications} \
            -o ${sample}.extracted.txt \
            --unclassified ${sample}.unclassified.txt \
            --include-children \
            --include-parents
    """
}


process EXTRACT_KRAKEN_READS {

    tag "$sample"

    publishDir { "${params.outdir}/${sample}/kraken2" }, mode: 'copy'

    input:
    tuple val(sample), path(extracted_read_names), path(read1), path(read2)

    output:
    tuple val(sample), path("${sample}_R1.trim.classified.fastq.gz"), path("${sample}_R2.trim.classified.fastq.gz"), path("${sample}.extracted.txt.gz"), emit: reads

    script:
    """
    seqtk subseq ${read1} ${extracted_read_names} | gzip -c > "${sample}_R1.trim.classified.fastq.gz"
    seqtk subseq ${read2} ${extracted_read_names} | gzip -c > "${sample}_R2.trim.classified.fastq.gz"
    
    gzip -c ${extracted_read_names} > "${sample}.extracted.txt.gz"
    """

}

process ALIGN_READS_SORT {

    tag "$sample"

    publishDir "${params.outdir}/bam", mode: "copy"

    input:
    tuple val(sample), path(read1), path(read2)
    path(reference)

    output:
    tuple val(sample), path("${sample}.bam")

    script:
    """
    bwa index ${params.reference}

    bwa mem ${params.reference} ${read1} ${read2} | samtools sort -o ${sample}.bam

    samtools index ${sample}.bam
    """
}



workflow {

    samples = Channel
        .fromPath(params.samplesheet)
        .splitCsv(header:true)

    reads = samples.map { row ->
        tuple(
            row.sample,
            file(row.fastq_1),
            file(row.fastq_2)
        )
    }

    FASTQC(reads)

    FASTP(reads)

    trimmed_reads_ch = FASTP.out.map {sample, r1, r2, html, json -> tuple(sample, r1, r2)}

    KRAKEN2(trimmed_reads_ch)

    EXTRACT_KRAKEN_READ_NAMES(KRAKEN2.out.kraken_files)

    // combine the file output of EXTRACT_KRAKEN_READ_NAMES with the fastp-trimmed FASTQ files to pass into EXTRACT_KRAKEN_READS
    extracted_names_ch = EXTRACT_KRAKEN_READ_NAMES.out.names.map {
        sample, unclassified, extracted ->
        tuple(sample, extracted)
    }
    
    extract_reads_input_ch = extracted_names_ch.join(trimmed_reads_ch)

    EXTRACT_KRAKEN_READS(extract_reads_input_ch)

    classified_reads_ch = EXTRACT_KRAKEN_READS.out.reads.map {
        sample, read1, read2, extracted ->
        tuple(sample, read1, read2)
    }

    ALIGN_READS_SORT(classified_reads_ch)
}

// process SNP_CALLING {

//     tag "$sample"

//     publishDir "${params.outdir}/vcf", mode: "copy"

//     input:
//     tuple val(sample), path(bam)

//     output:
//     tuple val(sample), path("${sample}.vcf.gz")

//     script:
//     """
//     bcftools mpileup \
//       -Ou \
//       -f ${params.reference} \
//       ${bam} \
//     | bcftools call \
//       -mv \
//       -Oz \
//       -o ${sample}.vcf.gz

//     bcftools index ${sample}.vcf.gz
//     """
// }


// process SNP_FILTER {

//     publishDir "${params.outdir}/filtered", mode: "copy"

//     input:
//     path vcfs

//     output:
//     path "filtered_snps.vcf.gz"

//     script:
//     """
//     bcftools merge \
//       ${vcfs} \
//       -Oz \
//       -o merged.vcf.gz

//     bcftools filter \
//       -i 'QUAL>30 && DP>10' \
//       merged.vcf.gz \
//       -Oz \
//       -o filtered_snps.vcf.gz

//     bcftools index filtered_snps.vcf.gz
//     """
// }


// process IQTREE {

//     publishDir "${params.outdir}/tree", mode: "copy"

//     input:
//     path alignment

//     output:
//     path "*treefile"

//     script:
//     """
//     iqtree2 \
//       -s ${alignment} \
//       -m GTR+G \
//       -bb 1000
//     """
// }


// workflow {

//     samples = Channel
//         .fromPath(params.samplesheet)
//         .splitCsv(header:true)


//     reads = samples.map {
//         row ->
//         tuple(
//             row.sample,
//             file(row.fastq_1),
//             file(row.fastq_2)
//         )
//     }


//     FASTP(reads)

//     KRAKEN2(FASTP.out)

//     BWA(FASTP.out)

//     SNP_CALLING(BWA.out)

//     SNP_FILTER(SNP_CALLING.out.collect())

// }


