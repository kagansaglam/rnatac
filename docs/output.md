# kagansaglam/rnatac: Output

| Directory | Content |
|---|---|
| `fastqc/`, `fastp/` | Raw read QC, trimming reports |
| `genome/` | Indexes and transcript sequences built by the run |
| `rnaseq/star/` | Sorted BAM files with index, STAR logs, splice junctions, samtools stats (`--aligner star`) |
| `rnaseq/featurecounts/` | Gene counts per sample (`--aligner star`) |
| `rnaseq/salmon/` | Transcript quantification per sample (`--aligner salmon`) |
| `rnaseq/counts/rnaseq.gene_counts.tsv` | Gene x sample count matrix, for both aligners |
| `multiqc/` | Combined QC report |
| `pipeline_info/` | Software versions, resource use, parameters |
