//
// RNA-seq: gene-level counts, either from STAR alignments (featureCounts) or from Salmon
//

include { CUSTOM_TX2GENE        } from '../../../modules/nf-core/custom/tx2gene/main'
include { MERGE_FEATURECOUNTS   } from '../../../modules/local/merge_featurecounts/main'
include { SALMON_QUANT          } from '../../../modules/nf-core/salmon/quant/main'
include { SAMTOOLS_INDEX        } from '../../../modules/nf-core/samtools/index/main'
include { SAMTOOLS_STATS        } from '../../../modules/nf-core/samtools/stats/main'
include { STAR_ALIGN            } from '../../../modules/nf-core/star/align/main'
include { SUBREAD_FEATURECOUNTS } from '../../../modules/nf-core/subread/featurecounts/main'
include { TXIMETA_TXIMPORT      } from '../../../modules/nf-core/tximeta/tximport/main'

workflow RNASEQ {

    take:
    ch_reads            // channel: [ meta, [ trimmed fastqs ] ]
    ch_gtf              // channel: [ meta, gtf ]
    ch_star_index       // channel: [ meta, index ]
    ch_salmon_index     // channel: [ meta, index ]
    ch_transcript_fasta // channel: [ meta, transcripts ]
    aligner             //  string: 'star' or 'salmon'

    main:

    def ch_multiqc_files = channel.empty()
    def ch_bam           = channel.empty()
    def ch_counts        = channel.empty()
    def ch_lengths       = channel.empty()

    if (aligner == 'star') {
        STAR_ALIGN(ch_reads, ch_star_index, ch_gtf, false)
        SAMTOOLS_INDEX(STAR_ALIGN.out.bam_sorted_aligned)
        ch_bam = STAR_ALIGN.out.bam_sorted_aligned.join(SAMTOOLS_INDEX.out.index)

        SAMTOOLS_STATS(ch_bam, [[], [], []])
        SUBREAD_FEATURECOUNTS(
            STAR_ALIGN.out.bam_sorted_aligned.combine(ch_gtf.map { _meta, gtf -> gtf })
        )

        MERGE_FEATURECOUNTS(
            SUBREAD_FEATURECOUNTS.out.counts
                .map { _meta, table -> table }
                .collect(sort: { table -> table.name })
                .map { tables -> [[id: 'rnaseq'], tables] }
        )
        ch_counts = MERGE_FEATURECOUNTS.out.counts

        ch_multiqc_files = STAR_ALIGN.out.log_final
            .mix(SAMTOOLS_STATS.out.stats)
            .mix(SUBREAD_FEATURECOUNTS.out.summary)
            .map { _meta, report -> report }
    }
    else {
        SALMON_QUANT(
            ch_reads,
            ch_salmon_index
                .combine(ch_gtf.map { _meta, gtf -> gtf })
                .combine(ch_transcript_fasta.map { _meta, transcripts -> transcripts })
                .map { meta, index, gtf, _transcripts -> [meta, index, gtf, []] }
                .first(),
        )

        def ch_quants = SALMON_QUANT.out.results
            .map { _meta, quant -> quant }
            .collect(sort: { quant -> quant.name })
            .map { quants -> [[id: 'rnaseq'], quants] }

        CUSTOM_TX2GENE(ch_gtf, ch_quants, 'salmon', 'gene_id', 'gene_name')
        TXIMETA_TXIMPORT(ch_quants, CUSTOM_TX2GENE.out.tx2gene, 'salmon')
        ch_counts = TXIMETA_TXIMPORT.out.counts_gene
        ch_lengths = TXIMETA_TXIMPORT.out.lengths_gene

        ch_multiqc_files = SALMON_QUANT.out.results.map { _meta, quant -> quant }
    }

    emit:
    bam           = ch_bam           // channel: [ meta, bam, bai ] (star only)
    counts        = ch_counts        // channel: [ meta, gene_counts.tsv ]
    lengths       = ch_lengths       // channel: [ meta, gene_lengths.tsv ] (salmon only)
    multiqc_files = ch_multiqc_files // channel: [ files ]
}
