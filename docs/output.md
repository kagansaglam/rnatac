# kagansaglam/rnatac: Output

| Directory | Content |
|---|---|
| `fastqc/`, `fastp/` | Raw read QC, trimming reports |
| `genome/` | Indexes and transcript sequences built by the run |
| `rnaseq/star/` | Sorted BAM files with index, STAR logs, splice junctions, samtools stats (`--aligner star`) |
| `rnaseq/featurecounts/` | Gene counts per sample (`--aligner star`) |
| `rnaseq/salmon/` | Transcript quantification per sample (`--aligner salmon`) |
| `rnaseq/counts/rnaseq.gene_counts.tsv` | Gene x sample count matrix, for both aligners |
| `atacseq/bowtie2/`, `atacseq/qc/` | Alignment logs, duplicate metrics, reads per chromosome |
| `atacseq/bam/` | Filtered BAM files with index |
| `atacseq/macs3/` | Peaks and summits per sample |
| `atacseq/consensus/` | Common peak set (BED, SAF); `support.tsv` lists the supporting replicates per condition |
| `atacseq/counts/atacseq.peak_counts.tsv` | Peak x sample count matrix; peak names are 1-based positions |
| `multiqc/` | Combined QC report |
| `pipeline_info/` | Software versions, resource use, parameters |
