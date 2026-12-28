# rnatac

[![Pipeline test](https://github.com/kagansaglam/rnatac/actions/workflows/ci.yml/badge.svg)](https://github.com/kagansaglam/rnatac/actions/workflows/ci.yml)
[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A525.10.4-23aa62.svg)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?logo=docker)](https://www.docker.com/)

A Nextflow pipeline that takes bulk RNA-seq and ATAC-seq from the same conditions and
relates differences in gene expression to differences in chromatin accessibility. It is
built on the nf-core template and nf-core modules; it is not part of nf-core.

## Status

| Part | State |
|---|---|
| Samplesheet and parameter validation | works |
| Merging of sequencing runs, FastQC, fastp (both assays) | works |
| RNA-seq: STAR + featureCounts, or Salmon + tximport, to a gene count matrix | works |
| ATAC-seq: Bowtie2, filtering, MACS3 peaks, common peak set, peak count matrix | works |
| Differential expression and accessibility between two conditions (DESeq2) | works |
| Peaks linked to genes, both changes compared, summary in the MultiQC report | works |

## Usage

```bash
nextflow run kagansaglam/rnatac -profile test,docker --outdir results     # small yeast data
nextflow run kagansaglam/rnatac -profile docker \
    --input samplesheet.csv --fasta genome.fa --gtf genes.gtf \
    --macs_gsize hs --target_condition HepG2 --reference_condition K562 --outdir results
```

`samplesheet.csv` has one row per pair of FASTQ files; rows with the same `sample` are
sequencing runs of one library and are merged:

```csv
sample,assay,condition,replicate,fastq_1,fastq_2,strandedness
K562_RNA_REP1,rna,K562,1,rna1_R1.fastq.gz,rna1_R2.fastq.gz,reverse
K562_ATAC_REP1,atac,K562,1,atac1_R1.fastq.gz,atac1_R2.fastq.gz,
```

`strandedness` (`unstranded`, `forward` or `reverse`) is required for RNA-seq.

| Parameter | Default | Meaning |
|---|---|---|
| `--aligner` | `star` | `star`: genome alignment and featureCounts. `salmon`: transcript quantification summarised to genes |
| `--star_index`, `--salmon_index` | built | Existing index directory |
| `--star_sa_sparse_d` | `1` | `2` roughly halves the memory of a human STAR index |
| `--macs_gsize` | none | Effective genome size for MACS3 (`hs`, `mm` or a number), required for ATAC-seq |
| `--blacklist` | none | BED file of regions to leave out, such as the ENCODE blacklist |
| `--mito_name` | `chrM` | Mitochondrial sequence, removed before peak calling |
| `--min_mapq` | `30` | Minimum mapping quality of ATAC-seq reads |
| `--min_peak_replicates` | `2` | Replicates of a condition that must share a peak |
| `--target_condition`, `--reference_condition` | none | Two conditions of the samplesheet to compare; positive fold changes are higher in the target. Without them the pipeline ends at the count matrices |
| `--alpha`, `--min_log2fc` | `0.05`, `1` | A gene or peak counts as changed below this adjusted p-value and from this absolute log2 fold change |
| `--promoter_window`, `--link_distance` | `1000`, `50000` | Largest distance from a transcription start site for a promoter peak and for any other linked peak |
| `--bowtie2_index` | built | Existing index directory |

`-profile workstation,docker` limits every step to 8 CPUs and 26 GB and uses the sparse
STAR index, for human data on a machine with 32 GB of memory.

The two RNA-seq routes treat reads that fit several places differently: featureCounts
leaves them out, Salmon divides them between the candidates. Gene families and repeats
therefore get higher counts from Salmon.

## ATAC-seq route

1. Bowtie2 aligns the pairs (`--very-sensitive -X 2000`), Picard marks duplicates.
2. Kept are nuclear, properly paired, non-duplicate fragments with both mates at or above
   `--min_mapq` and outside the blacklist.
3. MACS3 calls peaks per sample on whole fragments (`BAMPE`).
4. Overlapping peaks of the replicates of a condition are merged and kept if enough
   replicates support them. The regions of all conditions are merged into one peak set.
5. featureCounts counts the fragments of every sample in that set.

## Linking accessibility to expression

1. DESeq2 compares the two conditions, for genes and for the peaks of the common set.
2. A peak within `--promoter_window` of a transcription start site is a promoter peak of that
   gene. Any other peak goes to the gene with the nearest start site within `--link_distance`.
3. Of several promoter peaks of a gene, the one with the most fragments represents it.
4. The report shows how genes change when their promoter opens, closes or stays the same, and
   the rank correlation of the two fold changes.

Distance is a simple rule: an enhancer can act on a gene that is not the nearest one. The
result is an association, not proof that a region regulates the gene.

## Test data

The `test` profile uses sub-sampled *S. cerevisiae* reads from
[nf-core/test-datasets](https://github.com/nf-core/test-datasets): RNA-seq from GSE110004
and ATAC-seq from GSE66386. The studies are unrelated, so the test shows that the pipeline
runs, not a biological result.

## Credits

Written by Kagan Saglam with the [nf-core](https://nf-co.re) template and modules
(MIT license). Tools are listed in [`CITATIONS.md`](CITATIONS.md).

> Ewels PA et al. The nf-core framework for community-curated bioinformatics pipelines.
> _Nat Biotechnol._ 2020;38:276-278. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
