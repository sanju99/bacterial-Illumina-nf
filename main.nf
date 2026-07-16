nextflow.enable.dsl=2

params.samplesheet = "${projectDir}/samplesheet.csv"
params.reference = "${projectDir}/references/GCF_000006945.2_ASM694v2_genomic.fna"
params.kraken_db = "${projectDir}/references/kraken2_db"
params.outdir = "${projectDir}/results"


process FASTQC {

    cpus 2
    memory '4 GB'
    time '1h'

    tag "$sample"
    conda 'bioconda::fastqc'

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

    cpus 2
    memory '4 GB'
    time '1h'

    tag "$sample"
    conda 'bioconda::fastp'

    publishDir { "${params.outdir}/${sample}/fastp" }, mode: 'copy'

    input:
    tuple val(sample), path(read1), path(read2)

    output:
    tuple val(sample),
      path("${sample}_R1.trim.fastq.gz"),
      path("${sample}_R2.trim.fastq.gz"),
      path("${sample}.html"),
      path("${sample}.json")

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

    cpus 4
    memory '16 GB'
    time '2h'

    tag "$sample"
    conda 'bioconda::kraken2'

    publishDir { "${params.outdir}/${sample}/kraken2" }, mode: 'copy'

    input:
    tuple val(sample), path(read1), path(read2)

    output:
    tuple val(sample),
      path("${sample}.kraken.classifications.gz"),
      path("${sample}.report")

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


process EXTRACT_KRAKEN_READS {
    
}


// process BWA {

//     tag "$sample"

//     publishDir "${params.outdir}/bam", mode: "copy"

//     input:
//     tuple val(sample), path(read1), path(read2)

//     output:
//     tuple val(sample), path("${sample}.bam")

//     script:
//     """
//     bwa mem index ${params.reference}

//     bwa mem \
//       ${params.reference} \
//       ${read1} ${read2} \
//     | samtools sort \
//       -o ${sample}.bam

//     samtools index ${sample}.bam
//     """
// }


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

    trimmed_reads = FASTP.out.map {sample, r1, r2, html, json -> tuple(sample, r1, r2)}

    KRAKEN2(trimmed_reads)
}