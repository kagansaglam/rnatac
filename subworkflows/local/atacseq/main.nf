//
// ATAC-seq: alignment, filtering, peaks per sample, one peak set for all samples, counts
//

include { ATAC_FILTER_BAM                       } from '../../../modules/local/atac_filter_bam/main'
include { BOWTIE2_ALIGN                         } from '../../../modules/nf-core/bowtie2/align/main'
include { CONSENSUS_PEAKS                       } from '../../../modules/local/consensus_peaks/main'
include { MACS3_CALLPEAK                        } from '../../../modules/nf-core/macs3/callpeak/main'
include { MERGE_FEATURECOUNTS as MERGE_PEAK_COUNTS } from '../../../modules/local/merge_featurecounts/main'
include { PICARD_MARKDUPLICATES                 } from '../../../modules/nf-core/picard/markduplicates/main'
include { SAMTOOLS_FLAGSTAT                     } from '../../../modules/nf-core/samtools/flagstat/main'
include { SAMTOOLS_IDXSTATS                     } from '../../../modules/nf-core/samtools/idxstats/main'
include { SAMTOOLS_INDEX                        } from '../../../modules/nf-core/samtools/index/main'
include { SUBREAD_FEATURECOUNTS as COUNT_PEAKS  } from '../../../modules/nf-core/subread/featurecounts/main'

workflow ATACSEQ {

    take:
    ch_reads             // channel: [ meta, [ trimmed fastqs ] ]
    ch_bowtie2_index     // channel: [ meta, index ]
    blacklist            //  string: BED file of regions to leave out, or null
    mito_name            //  string: name of the mitochondrial sequence in the FASTA
    min_mapq             // integer: minimum mapping quality
    macs_gsize           //  string: effective genome size
    min_peak_replicates  // integer: replicates of a condition that must share a peak

    main:

    def blacklist_file = blacklist ? file(blacklist, checkIfExists: true) : []

    BOWTIE2_ALIGN(ch_reads, ch_bowtie2_index, [[], []], false, true)

    //
    // Mark duplicates, then QC on everything that was aligned
    //
    PICARD_MARKDUPLICATES(BOWTIE2_ALIGN.out.bam, [[], [], []])
    SAMTOOLS_INDEX(PICARD_MARKDUPLICATES.out.bam)
    def ch_marked = PICARD_MARKDUPLICATES.out.bam.join(SAMTOOLS_INDEX.out.index)
    SAMTOOLS_FLAGSTAT(ch_marked)
    SAMTOOLS_IDXSTATS(ch_marked)

    ATAC_FILTER_BAM(ch_marked, blacklist_file, mito_name, min_mapq)

    MACS3_CALLPEAK(
        ATAC_FILTER_BAM.out.bam.map { meta, bam, _bai -> [meta, bam, []] },
        macs_gsize,
    )

    CONSENSUS_PEAKS(
        MACS3_CALLPEAK.out.peak
            .toSortedList { a, b -> a[0].id <=> b[0].id }
            .filter { samples -> samples }
            .map { samples ->
                [[id: 'atacseq'], samples.collect { s -> s[0].id }, samples.collect { s -> s[0].condition }, samples.collect { s -> s[1] }]
            },
        min_peak_replicates,
    )

    //
    // Fragments per consensus peak and sample
    //
    COUNT_PEAKS(
        ATAC_FILTER_BAM.out.bam
            .map { meta, bam, _bai -> [meta, bam] }
            .combine(CONSENSUS_PEAKS.out.saf.map { _meta, saf -> saf })
    )
    MERGE_PEAK_COUNTS(
        COUNT_PEAKS.out.counts
            .map { _meta, table -> table }
            .collect(sort: { table -> table.name })
            .map { tables -> [[id: 'atacseq'], tables] }
    )

    def ch_multiqc_files = BOWTIE2_ALIGN.out.log
        .mix(PICARD_MARKDUPLICATES.out.metrics)
        .mix(SAMTOOLS_FLAGSTAT.out.flagstat)
        .mix(SAMTOOLS_IDXSTATS.out.idxstats)
        .mix(MACS3_CALLPEAK.out.xls)
        .mix(COUNT_PEAKS.out.summary)
        .map { _meta, report -> report }

    emit:
    bam             = ATAC_FILTER_BAM.out.bam       // channel: [ meta, bam, bai ]
    peaks           = MACS3_CALLPEAK.out.peak       // channel: [ meta, narrowPeak ]
    consensus_peaks = CONSENSUS_PEAKS.out.bed       // channel: [ meta, bed ]
    counts          = MERGE_PEAK_COUNTS.out.counts  // channel: [ meta, peak_counts.tsv ]
    multiqc_files   = ch_multiqc_files              // channel: [ files ]
}
