# Results on K562 and HepG2

Run of rnatac on [ENCODE data](../examples/encode_k562_hepg2): 10 libraries, 594 million read
pairs after trimming, GRCh38, GENCODE v29. The interactive
[MultiQC report](https://kagansaglam.github.io/rnatac/multiqc_report.html) shows all quality measures.

## Raw reads (FastQC)

![Number of reads, GC content, duplication and adapter content](images/fastqc_overview.png)

FastQC on read 1 of each library, before trimming. **a** Unique and duplicate reads; FastQC
estimates duplicates from the sequence alone. RNA-seq has many, because reads of highly
expressed genes repeat. **b** GC content. **c** How often a sequence occurs. **d** Adapter content:
ATAC-seq fragments are often shorter than the read, which then runs into the adapter. fastp
removes it.

![Base quality along the read](images/read_quality.png)

Mean base quality of all 20 FASTQ files stays above 30, one error in 1,000 bases.

## Alignment and filtering

![Library quality](images/library_qc.png)

| Library | Read pairs (M) | Aligned (%) | Duplicates (%) | Mitochondrial (%) | Fragments in peaks (%) |
|---|---|---|---|---|---|
| HepG2_RNA_REP1 | 75.0 | 96.3 | n/a | n/a | n/a |
| HepG2_RNA_REP2 | 33.4 | 96.6 | n/a | n/a | n/a |
| K562_RNA_REP1 | 36.3 | 96.7 | n/a | n/a | n/a |
| K562_RNA_REP2 | 38.4 | 97.3 | n/a | n/a | n/a |
| HepG2_ATAC_REP1 | 70.9 | 99.1 | 11.8 | 4.8 | 48.6 |
| HepG2_ATAC_REP2 | 64.1 | 98.7 | 11.9 | 5.8 | 45.0 |
| HepG2_ATAC_REP3 | 75.1 | 98.3 | 19.4 | 9.5 | 52.1 |
| K562_ATAC_REP1 | 84.6 | 99.1 | 18.7 | 12.1 | 44.1 |
| K562_ATAC_REP2 | 57.0 | 99.3 | 20.1 | 15.2 | 45.5 |
| K562_ATAC_REP3 | 59.0 | 99.2 | 16.4 | 11.3 | 45.3 |

Read pairs after trimming. Duplicates and mitochondrial reads are shares of all ATAC-seq reads
before filtering; both are removed. Fragments in peaks are counted after filtering, in the common
set of 135,004 regions.

## Replicates

![Correlation between libraries](images/replicate_similarity.png)

Pearson correlation of log2 counts per million. Replicates of a cell line are close to each other
and the two cell lines are apart, in both assays.

## Changed genes and regions

![Change against mean count](images/differential.png)

DESeq2, HepG2 compared with K562. Coloured: adjusted p-value below 0.05 and at least a two-fold
difference. 22,455 genes and 135,004 regions were tested. Fold changes are not shrunken; the lines
of points on the outside are genes and regions with no reads in one cell line.

| | Higher in HepG2 | Higher in K562 |
|---|---|---|
| Genes | 4,522 | 4,112 |
| Open-chromatin regions | 43,890 | 42,274 |

## Expression and accessibility

![Expression and promoter accessibility](images/rna_atac_integration.png)

| Promoter in HepG2 | Genes | Expression up | Unchanged | Expression down |
|---|---|---|---|---|
| opens | 2,870 | 64% | 31% | 5% |
| unchanged | 10,913 | 20% | 69% | 11% |
| closes | 4,379 | 4% | 50% | 46% |

- The rank correlation of the two changes is 0.61 at promoters and 0.39 for more distant regions,
  which are assigned to the nearest gene.
- 4,157 genes change in both assays, 3,858 of them (93%) in the same direction.
- About a third of the genes with an opening promoter do not go up: open chromatin alone does not
  determine expression.

This is an association between two very different cell lines, not proof that one change causes
the other.

## Comparison with ENCODE

![Comparison with ENCODE](images/encode_comparison.png)

| | K562 | HepG2 |
|---|---|---|
| Correlation of gene expression with ENCODE, per replicate | 0.96, 0.96 | 0.96, 0.97 |
| ENCODE high-confidence peaks found | 80% | 87% |
| The same with peaks of the other cell line (control) | 55% | 47% |

The changes between the cell lines correlate at r = 0.98 over 18,222 genes. ENCODE files: gene
quantifications ENCFF713BHS, ENCFF366SYN, ENCFF103FSL and ENCFF692QVJ; conservative IDR peaks
ENCFF855PCP and ENCFF536RJV. ENCODE counts genes with RSEM, which divides reads that fit several
genes, and called peaks on all ATAC-seq reads, twice the number used here.
