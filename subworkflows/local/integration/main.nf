//
// Differential expression and accessibility between two conditions, and the link between them
//

include { DESEQ2_DIFFERENTIAL as DESEQ2_RNA  } from '../../../modules/nf-core/deseq2/differential/main'
include { DESEQ2_DIFFERENTIAL as DESEQ2_ATAC } from '../../../modules/nf-core/deseq2/differential/main'
include { LINK_PEAKS_TO_GENES                } from '../../../modules/local/link_peaks_to_genes/main'

workflow INTEGRATION {

    take:
    ch_samples          // channel: [ meta, ... ] of all samples
    ch_gene_counts      // channel: [ meta, gene_counts.tsv ]
    ch_gene_lengths     // channel: [ meta, gene_lengths.tsv ] (salmon only)
    ch_peak_counts      // channel: [ meta, peak_counts.tsv ]
    ch_consensus_peaks  // channel: [ meta, bed ]
    ch_gtf              // channel: [ meta, gtf ]
    target              //  string: condition of interest
    reference           //  string: condition it is compared with

    main:

    def contrast = [id: "${target}_vs_${reference}", target: target, reference: reference]

    def ch_design = ch_samples
        .map { row -> row[0] }
        .collectFile(seed: 'sample,condition', newLine: true, sort: true) { meta ->
            ["${meta.assay}.design.csv", "${meta.id},${meta.condition}"]
        }
        .branch { design ->
            rna: design.name == 'rna.design.csv'
            atac: true
        }

    def ch_no_controls = channel.value([[], []])

    DESEQ2_RNA(
        ch_gene_counts.map { _meta, _counts -> [contrast + [assay: 'rna'], 'condition', reference, target, '', ''] },
        ch_design.rna.combine(ch_gene_counts).map { design, meta, counts -> [meta, design, counts] },
        ch_no_controls,
        ch_gene_lengths.ifEmpty([[], []]),
    )

    DESEQ2_ATAC(
        ch_peak_counts.map { _meta, _counts -> [contrast + [assay: 'atac'], 'condition', reference, target, '', ''] },
        ch_design.atac.combine(ch_peak_counts).map { design, meta, counts -> [meta, design, counts] },
        ch_no_controls,
        [[], []],
    )

    LINK_PEAKS_TO_GENES(
        DESEQ2_RNA.out.results
            .combine(DESEQ2_ATAC.out.results)
            .combine(ch_consensus_peaks)
            .map { _meta, rna, _meta2, atac, _meta3, bed -> [contrast, rna, atac, bed] },
        ch_gtf.map { _meta, gtf -> gtf },
    )

    emit:
    rna_results   = DESEQ2_RNA.out.results          // channel: [ meta, tsv ]
    atac_results  = DESEQ2_ATAC.out.results         // channel: [ meta, tsv ]
    genes         = LINK_PEAKS_TO_GENES.out.genes   // channel: [ meta, tsv ]
    peaks         = LINK_PEAKS_TO_GENES.out.peaks   // channel: [ meta, tsv ]
    summary       = LINK_PEAKS_TO_GENES.out.summary // channel: [ meta, tsv ]
    multiqc_files = LINK_PEAKS_TO_GENES.out.multiqc.map { _meta, files -> files }.flatten() // channel: [ files ]
}
