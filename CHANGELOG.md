# kagansaglam/rnatac: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.1.0dev - [unreleased]

Initial release of kagansaglam/rnatac, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Samplesheet for both assays, merging of sequencing runs, FastQC and fastp
- RNA-seq route to gene counts with STAR and featureCounts or with Salmon and tximport
- ATAC-seq route to a peak count matrix with Bowtie2, Picard, SAMtools, MACS3 and featureCounts
- Comparison of two conditions with DESeq2, peaks linked to genes, summary in the MultiQC report
- ENCODE K562 and HepG2 example data set
- `test` and `workstation` profiles

### `Fixed`

- CI no longer depends on the institution settings of nf-core/configs; test data are pinned to a commit

### `Dependencies`

### `Deprecated`
