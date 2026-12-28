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
| `differential/rnaseq/`, `differential/atacseq/` | DESeq2 results, size factors, dispersion plots |
| `integration/*.genes.tsv` | One row per gene: change in expression, its promoter peak, number of distal peaks that open or close |
| `integration/*.peaks.tsv` | One row per peak and linked gene, with the distance to the start site |
| `integration/*.summary.tsv` | Numbers of changed genes and peaks, correlations, agreement of direction |
| `multiqc/` | Combined QC report |
| `pipeline_info/` | Software versions, resource use, parameters |
