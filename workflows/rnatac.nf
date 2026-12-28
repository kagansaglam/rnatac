/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { ATACSEQ                } from '../subworkflows/local/atacseq'
include { FASTQ_QC_TRIM          } from '../subworkflows/local/fastq_qc_trim'
include { INTEGRATION            } from '../subworkflows/local/integration'
include { PREPARE_GENOME         } from '../subworkflows/local/prepare_genome'
include { RNASEQ                 } from '../subworkflows/local/rnaseq'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_rnatac_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow RNATAC {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    fasta
    gtf
    aligner
    star_index
    salmon_index
    bowtie2_index
    blacklist
    mito_name
    min_mapq
    macs_gsize
    min_peak_replicates
    target_condition
    reference_condition
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // Reference files: only what the samples in the samplesheet need
    //
    def ch_has_rna = ch_samplesheet
        .filter { meta, _fastqs -> meta.assay == 'rna' }
        .map { _meta, _fastqs -> true }
        .first()
    def ch_has_atac = ch_samplesheet
        .filter { meta, _fastqs -> meta.assay == 'atac' }
        .map { _meta, _fastqs ->
            if (!macs_gsize) {
                error("ATAC-seq samples need --macs_gsize, the effective genome size: 'hs', 'mm' or a number")
            }
            true
        }
        .first()

    PREPARE_GENOME(fasta, gtf, star_index, salmon_index, bowtie2_index, aligner, ch_has_rna, ch_has_atac)

    //
    // Both assays: merge runs, FastQC, fastp
    //
    FASTQ_QC_TRIM(ch_samplesheet)
    ch_multiqc_files = ch_multiqc_files.mix(FASTQ_QC_TRIM.out.multiqc_files)

    def ch_trimmed = FASTQ_QC_TRIM.out.reads.branch { meta, _fastqs ->
        rna: meta.assay == 'rna'
        atac: meta.assay == 'atac'
    }

    //
    // RNA-seq: gene counts
    //
    RNASEQ(
        ch_trimmed.rna,
        PREPARE_GENOME.out.gtf,
        PREPARE_GENOME.out.star_index,
        PREPARE_GENOME.out.salmon_index,
        PREPARE_GENOME.out.transcript_fasta,
        aligner,
    )
    ch_multiqc_files = ch_multiqc_files.mix(RNASEQ.out.multiqc_files)

    //
    // ATAC-seq: peaks and counts per consensus peak
    //
    ATACSEQ(
        ch_trimmed.atac,
        PREPARE_GENOME.out.bowtie2_index,
        blacklist,
        mito_name,
        min_mapq,
        macs_gsize,
        min_peak_replicates,
    )
    ch_multiqc_files = ch_multiqc_files.mix(ATACSEQ.out.multiqc_files)

    //
    // Both assays: changes between two conditions, and peaks linked to genes
    //
    if (target_condition || reference_condition) {
        if (!target_condition || !reference_condition) {
            error("--target_condition and --reference_condition have to be given together")
        }
        INTEGRATION(
            ch_samplesheet,
            RNASEQ.out.counts,
            RNASEQ.out.lengths,
            ATACSEQ.out.counts,
            ATACSEQ.out.consensus_peaks,
            PREPARE_GENOME.out.gtf,
            target_condition,
            reference_condition,
        )
        ch_multiqc_files = ch_multiqc_files.mix(INTEGRATION.out.multiqc_files)
    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'rnatac_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'rnatac'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    gene_counts    = RNASEQ.out.counts           // channel: [ meta, gene_counts.tsv ]
    peak_counts    = ATACSEQ.out.counts          // channel: [ meta, peak_counts.tsv ]
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
