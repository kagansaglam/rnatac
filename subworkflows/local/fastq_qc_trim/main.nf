//
// Shared by both assays: merge sequencing runs of a library, raw read QC, trimming
//

include { CAT_FASTQ } from '../../../modules/nf-core/cat/fastq/main'
include { FASTP     } from '../../../modules/nf-core/fastp/main'
include { FASTQC    } from '../../../modules/nf-core/fastqc/main'

workflow FASTQ_QC_TRIM {

    take:
    ch_reads // channel: [ meta, [ fastqs of all runs ] ]

    main:

    def ch_by_runs = ch_reads.branch { meta, fastqs ->
        several: fastqs.size() > (meta.single_end ? 1 : 2)
        one: true
    }

    CAT_FASTQ(ch_by_runs.several)
    def ch_merged = CAT_FASTQ.out.reads.mix(ch_by_runs.one)

    FASTQC(ch_merged)

    FASTP(
        ch_merged.map { meta, fastqs -> [meta, fastqs, []] },
        false,
        false,
        false,
    )

    def ch_multiqc_files = FASTQC.out.zip.mix(FASTP.out.json).map { _meta, report -> report }

    emit:
    reads         = FASTP.out.reads  // channel: [ meta, [ trimmed fastqs ] ]
    multiqc_files = ch_multiqc_files // channel: [ files ]
}
