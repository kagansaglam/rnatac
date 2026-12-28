#!/usr/bin/env python3
"""Relate changes in chromatin accessibility to changes in expression of nearby genes.

A peak is a promoter peak of every gene with a transcription start site (TSS) within
--promoter-window. Any other peak is assigned to the gene with the nearest TSS, up to
--link-distance. Only genes and peaks with an adjusted p-value in the DESeq2 tables are
used, and a change counts if padj < --alpha and |log2 fold change| >= --min-log2fc.

Output:
  PREFIX.peaks.tsv    one row per peak and gene
  PREFIX.genes.tsv    one row per gene: expression, its promoter peak, distal peaks
  PREFIX.summary.tsv  the numbers behind the report
  PREFIX.*_mqc.tsv    sections of the MultiQC report
"""
import argparse
import csv
import re
import sys
from bisect import bisect_left
from collections import defaultdict

ATTRIBUTE = re.compile(r'(\S+) "([^"]*)"')
EXPRESSION = ("up", "unchanged", "down")
CHROMATIN = ("opening", "unchanged", "closing")


def read_tss(gtf):
    """TSS of every transcript from its exons, so that no gene or transcript lines are needed."""
    transcripts, names = {}, {}
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            field = line.rstrip("\n").split("\t")
            if len(field) < 9 or field[2] != "exon":
                continue
            attributes = dict(ATTRIBUTE.findall(field[8]))
            gene = attributes["gene_id"]
            names[gene] = attributes.get("gene_name") or gene
            key = (gene, attributes.get("transcript_id", gene), field[0], field[6])
            start, end = int(field[3]), int(field[4])
            low, high = transcripts.get(key, (start, end))
            transcripts[key] = (min(low, start), max(high, end))
    tss = defaultdict(set)
    for (gene, _transcript, chrom, strand), (low, high) in transcripts.items():
        tss[chrom].add((high if strand == "-" else low, gene))
    return {chrom: sorted(sites) for chrom, sites in tss.items()}, names


def read_results(path, id_name):
    results = {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["padj"] not in ("NA", ""):
                results[row[id_name]] = tuple(float(row[c]) for c in ("baseMean", "log2FoldChange", "padj"))
    if not results:
        sys.exit(f"{path}: no row has an adjusted p-value")
    return results


def change(result, alpha, min_log2fc, labels):
    _mean, log2fc, padj = result
    if padj < alpha and abs(log2fc) >= min_log2fc:
        return labels[0] if log2fc > 0 else labels[2]
    return labels[1]


def gap(start, end, position):
    """Bases between a 0-based half-open interval and a 1-based position; 0 if it is inside."""
    if position <= start:
        return start + 1 - position
    return max(0, position - end)


def assign(chrom, start, end, tss, promoter_window, link_distance):
    """[(gene, distance, class)] for one peak."""
    sites = tss.get(chrom)
    if not sites:
        return []
    near = {}
    i = bisect_left(sites, (start + 1 - link_distance, ""))
    while i < len(sites) and sites[i][0] <= end + link_distance:
        position, gene = sites[i]
        distance = gap(start, end, position)
        if distance < near.get(gene, link_distance + 1):
            near[gene] = distance
        i += 1
    promoters = [(gene, d, "promoter") for gene, d in sorted(near.items()) if d <= promoter_window]
    if promoters or not near:
        return promoters
    gene = min(near, key=lambda g: (near[g], g))
    return [(gene, near[gene], "distal")]


def ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    out = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        for k in range(i, j + 1):
            out[order[k]] = (i + j) / 2
        i = j + 1
    return out


def spearman(x, y):
    if len(x) < 3:
        return float("nan")
    x, y = ranks(x), ranks(y)
    mx, my = sum(x) / len(x), sum(y) / len(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / (sxx * syy) ** 0.5 if sxx and syy else float("nan")


def fraction(part, whole):
    return part / whole if whole else float("nan")


def write_tsv(path, header, rows, comments=()):
    with open(path, "w", newline="") as fh:
        for comment in comments:
            fh.write(f"# {comment}\n")
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--peaks", required=True, help="BED file, peak name in column 4")
    parser.add_argument("--rna", required=True, help="DESeq2 table with gene_id")
    parser.add_argument("--atac", required=True, help="DESeq2 table with peak_id")
    parser.add_argument("--target", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--min-log2fc", type=float, default=1)
    parser.add_argument("--promoter-window", type=int, default=1000)
    parser.add_argument("--link-distance", type=int, default=50000)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()
    if args.link_distance < args.promoter_window:
        sys.exit("--link-distance must not be smaller than --promoter-window")

    rna = read_results(args.rna, "gene_id")
    atac = read_results(args.atac, "peak_id")
    all_tss, names = read_tss(args.gtf)
    if not any(gene in names for gene in rna):
        sys.exit("no gene of the DESeq2 table is in the GTF file")
    tss = {}
    for chrom, sites in all_tss.items():
        tested = [site for site in sites if site[1] in rna]
        if tested:
            tss[chrom] = tested

    expression = {g: change(r, args.alpha, args.min_log2fc, EXPRESSION) for g, r in rna.items()}
    chromatin = {p: change(r, args.alpha, args.min_log2fc, CHROMATIN) for p, r in atac.items()}

    links, by_gene, n_linked = [], defaultdict(list), 0
    with open(args.peaks) as fh:
        for line in fh:
            chrom, start, end, peak = line.rstrip("\n").split("\t")[:4]
            if peak not in atac:
                continue
            found = assign(chrom, int(start), int(end), tss, args.promoter_window, args.link_distance)
            n_linked += bool(found)
            for gene, distance, kind in found:
                by_gene[gene].append((kind, distance, peak))
                links.append(
                    (peak, chrom, start, end, kind, distance, gene, names[gene], *atac[peak], chromatin[peak],
                     *rna[gene], expression[gene])
                )
    results = ("baseMean", "log2FoldChange", "padj")
    write_tsv(
        f"{args.prefix}.peaks.tsv",
        ["peak_id", "chrom", "start", "end", "class", "distance_to_tss", "gene_id", "gene_name",
         *(f"atac_{c}" for c in results), "chromatin", *(f"rna_{c}" for c in results), "expression"],
        links,
    )

    # One promoter peak per gene, the most accessible one
    genes, promoter = [], {}
    for gene in sorted(rna):
        peaks = by_gene.get(gene, [])
        own = [peak for kind, _distance, peak in peaks if kind == "promoter"]
        distal = [chromatin[peak] for kind, _distance, peak in peaks if kind == "distal"]
        row = [gene, names.get(gene, gene), *rna[gene], expression[gene]]
        if own:
            promoter[gene] = max(own, key=lambda peak: (atac[peak][0], peak))
            row += [promoter[gene], *atac[promoter[gene]], chromatin[promoter[gene]]]
        else:
            row += ["NA"] * 5
        genes.append(row + [len(distal), distal.count("opening"), distal.count("closing")])
    write_tsv(
        f"{args.prefix}.genes.tsv",
        ["gene_id", "gene_name", *(f"rna_{c}" for c in results), "expression", "promoter_peak",
         *(f"promoter_{c}" for c in results), "promoter_chromatin", "distal_peaks", "distal_opening", "distal_closing"],
        genes,
    )

    table = {c: {e: 0 for e in EXPRESSION} for c in CHROMATIN}
    for gene, peak in promoter.items():
        table[chromatin[peak]][expression[gene]] += 1
    both = [(g, p) for g, p in promoter.items() if expression[g] != "unchanged" and chromatin[p] != "unchanged"]
    same = sum((rna[g][1] > 0) == (atac[p][1] > 0) for g, p in both)
    distal = [row for row in links if row[4] == "distal"]
    summary = [
        ("genes tested", len(rna)),
        *((f"genes {e} in {args.target}", sum(v == e for v in expression.values())) for e in ("up", "down")),
        ("peaks tested", len(atac)),
        *((f"peaks {c} in {args.target}", sum(v == c for v in chromatin.values())) for c in ("opening", "closing")),
        ("peaks assigned to a gene", n_linked),
        ("genes with a promoter peak", len(promoter)),
        ("promoter: Spearman correlation of the log2 fold changes",
         f"{spearman([atac[p][1] for p in promoter.values()], [rna[g][1] for g in promoter]):.3f}"),
        ("distal: Spearman correlation of the log2 fold changes",
         f"{spearman([r[9] for r in distal], [r[13] for r in distal]):.3f}"),
        ("genes changed in expression and at the promoter", len(both)),
        ("of these in the same direction", same),
        ("fraction in the same direction", f"{fraction(same, len(both)):.3f}"),
        *((f"fraction of genes up, promoter {c}", f"{fraction(table[c]['up'], sum(table[c].values())):.3f}")
          for c in CHROMATIN),
        *((f"fraction of genes down, promoter {c}", f"{fraction(table[c]['down'], sum(table[c].values())):.3f}")
          for c in CHROMATIN),
    ]
    write_tsv(f"{args.prefix}.summary.tsv", ["quantity", "value"], summary)

    contrast = f"{args.target} compared with {args.reference}"
    write_tsv(
        f"{args.prefix}.promoter_mqc.tsv",
        ["Promoter", *(f"expression {e}" for e in EXPRESSION)],
        [(f"promoter {c}", *(table[c][e] for e in EXPRESSION)) for c in CHROMATIN],
        [
            "id: 'rnatac_promoter'",
            "section_name: 'Expression and promoter accessibility'",
            f"description: '{contrast}. Genes grouped by the change of their promoter peak. A change has an "
            f"adjusted p-value below {args.alpha:g} and an absolute log2 fold change of at least {args.min_log2fc:g}.'",
            "plot_type: 'bargraph'",
            "pconfig:",
            "    id: 'rnatac_promoter_plot'",
            "    title: 'rnatac: Gene expression by promoter accessibility'",
            "    ylab: 'Genes'",
            "    cpswitch_c_active: False",
        ],
    )
    write_tsv(
        f"{args.prefix}.summary_mqc.tsv",
        ["Quantity", "Value"],
        summary,
        [
            "id: 'rnatac_integration'",
            "section_name: 'RNA-seq and ATAC-seq together'",
            f"description: '{contrast}. Peaks are assigned to genes by distance to the transcription start site.'",
            "plot_type: 'table'",
            "pconfig:",
            "    id: 'rnatac_integration_table'",
            "    title: 'rnatac: Integration summary'",
            "    no_violin: True",
        ],
    )


if __name__ == "__main__":
    main()
