//
// Reference files: use the indexes given by the user, build the missing ones
//

include { BOWTIE2_BUILD                  } from '../../../modules/nf-core/bowtie2/build/main'
include { GFFREAD as GFFREAD_TRANSCRIPTS } from '../../../modules/nf-core/gffread/main'
include { SALMON_INDEX                   } from '../../../modules/nf-core/salmon/index/main'
include { STAR_GENOMEGENERATE            } from '../../../modules/nf-core/star/genomegenerate/main'

workflow PREPARE_GENOME {

    take:
    fasta        //  string: genome FASTA
    gtf          //  string: gene annotation
    star_index   //  string: existing STAR index directory, or null
    salmon_index //  string: existing Salmon index directory, or null
    bowtie2_index //  string: existing Bowtie2 index directory, or null
    aligner      //  string: 'star' or 'salmon'
    has_rna      // channel: one item if the samplesheet contains RNA-seq, else empty
    has_atac     // channel: one item if the samplesheet contains ATAC-seq, else empty

    main:

    def ch_fasta = channel.value([[id: 'genome'], file(fasta, checkIfExists: true)])
    def ch_gtf   = channel.value([[id: 'genome'], file(gtf, checkIfExists: true)])

    def ch_star_index       = channel.empty()
    def ch_salmon_index     = channel.empty()
    def ch_transcript_fasta = channel.empty()

    if (aligner == 'star') {
        if (star_index) {
            ch_star_index = channel.value([[id: 'genome'], file(star_index, checkIfExists: true)])
        }
        else {
            STAR_GENOMEGENERATE(
                has_rna.combine(ch_fasta).map { _flag, meta, fa -> [meta, fa] },
                ch_gtf,
            )
            ch_star_index = STAR_GENOMEGENERATE.out.index.first()
        }
    }
    else {
        GFFREAD_TRANSCRIPTS(
            has_rna.combine(ch_gtf).map { _flag, meta, annotation -> [meta, annotation] },
            ch_fasta.map { _meta, fa -> fa },
        )
        ch_transcript_fasta = GFFREAD_TRANSCRIPTS.out.gffread_fasta.first()

        if (salmon_index) {
            ch_salmon_index = channel.value([[id: 'genome'], file(salmon_index, checkIfExists: true)])
        }
        else {
            SALMON_INDEX(
                ch_transcript_fasta.combine(ch_fasta).map { meta, transcripts, _meta2, fa -> [meta, transcripts, fa] }
            )
            ch_salmon_index = SALMON_INDEX.out.index.first()
        }
    }

    def ch_bowtie2_index = channel.empty()
    if (bowtie2_index) {
        ch_bowtie2_index = channel.value([[id: 'genome'], file(bowtie2_index, checkIfExists: true)])
    }
    else {
        BOWTIE2_BUILD(has_atac.combine(ch_fasta).map { _flag, meta, fa -> [meta, fa] })
        ch_bowtie2_index = BOWTIE2_BUILD.out.index.first()
    }

    emit:
    fasta            = ch_fasta            // channel: [ meta, fasta ]
    gtf              = ch_gtf              // channel: [ meta, gtf ]
    star_index       = ch_star_index       // channel: [ meta, index ]
    salmon_index     = ch_salmon_index     // channel: [ meta, index ]
    bowtie2_index    = ch_bowtie2_index    // channel: [ meta, index ]
    transcript_fasta = ch_transcript_fasta // channel: [ meta, transcripts ]
}
