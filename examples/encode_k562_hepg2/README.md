# K562 and HepG2 from ENCODE

| Assay | Cell line | Experiment | Replicates | Reads |
|---|---|---|---|---|
| total RNA-seq | K562 | [ENCSR885DVH](https://www.encodeproject.org/experiments/ENCSR885DVH/) | 2 | paired-end 50, reverse stranded |
| total RNA-seq | HepG2 | [ENCSR181ZGR](https://www.encodeproject.org/experiments/ENCSR181ZGR/) | 2 | paired-end 50, reverse stranded |
| ATAC-seq | K562 | [ENCSR868FGK](https://www.encodeproject.org/experiments/ENCSR868FGK/) | 3 | paired-end 100 |
| ATAC-seq | HepG2 | [ENCSR291GJU](https://www.encodeproject.org/experiments/ENCSR291GJU/) | 3 | paired-end 100 |

Within each assay both cell lines come from the same laboratory (RNA-seq: Eric Lécuyer,
IRCM; ATAC-seq: Michael Snyder, Stanford), the same sequencer model and the same release
date, so a laboratory effect is not confounded with the cell line.

The Lécuyer laboratory also released nuclear, cytosolic, membrane and insoluble fractions
as "total RNA-seq". The two experiments above are the unfractionated ones.

Each ATAC-seq replicate has four pairs of FASTQ files; the first two by accession are used.

Reference: GRCh38 primary assembly and GENCODE v29.

```bash
bash examples/encode_k562_hepg2/download.sh
```

`files.tsv` holds the ENCODE URL, size and md5 of every FASTQ file.

ATAC-seq regions that give artificial signal are left out with the ENCODE blacklist:

```bash
curl -fL -o data/reference/hg38-blacklist.v2.bed.gz \
    https://github.com/Boyle-Lab/Blacklist/raw/master/lists/hg38-blacklist.v2.bed.gz
```

Run (about 18 hours on 8 cores with 32 GB of memory):

```bash
nextflow run . -profile workstation,docker \
    --input examples/encode_k562_hepg2/samplesheet.csv \
    --fasta data/reference/GRCh38.primary_assembly.genome.fa \
    --gtf data/reference/gencode.v29.primary_assembly.annotation.gtf \
    --blacklist data/reference/hg38-blacklist.v2.bed.gz \
    --macs_gsize hs --target_condition HepG2 --reference_condition K562 \
    --outdir results_encode
```
