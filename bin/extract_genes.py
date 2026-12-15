#!/usr/bin/env python3
"""Select gene sets from the gbparse summary and write one FASTA file per gene.

Genes of each type are ranked by the number of sequences carrying them. Walking
down the ranking, a gene is kept while its count is at least --min_seq and it
does not drop sharply relative to the median of the BATCH genes ranked just
above it: count * FACTOR must not fall below that median.

Output: {outdir}/{TYPE}.{GENE}.fna, with headers ">{gene}_{acc}_{loc} {acc}".
"""

import argparse
import os
import sys
from collections import defaultdict

BATCH = {"CDS": 10, "tRNA": 5, "rRNA": 1}
FACTOR = 3


def read_summary(path):
    ranked = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            gene_type, gene, _name, count = line.rstrip("\n").split("\t")[:4]
            if gene_type in BATCH:
                ranked[gene_type].append((int(count), gene))
    for genes in ranked.values():
        genes.sort(key=lambda item: -item[0])
    return ranked


def count_kept(counts, min_seq, batch, factor=FACTOR):
    """Return how many leading counts (sorted descending) pass the filter."""
    kept = 0
    for rank in range(1, len(counts) + 1):
        count = counts[rank - 1]
        if count < min_seq:
            break
        if rank > batch:
            lo = counts[int(rank - (batch + 1) / 2) - 1]
            hi = counts[int(rank - batch / 2) - 1]
            threshold = (lo + hi) / 2
        else:
            threshold = count
        if count * factor < threshold:
            break
        kept = rank
    return kept


def write_gene_fastas(parsed_path, selected, outdir):
    entries = defaultdict(list)
    with open(parsed_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            gene_type, gene, acc, _count, loc, seq = fields[:6]
            key = (gene_type, gene)
            if key in selected:
                entries[key].append(f">{gene}_{acc}_{loc} {acc}\n{seq}\n")
    for (gene_type, gene), records in entries.items():
        path = os.path.join(outdir, f"{gene_type}.{gene}.fna")
        with open(path, "w") as out:
            out.writelines(records)


def main():
    parser = argparse.ArgumentParser(
        description="Select genes by sequence count and write one FASTA file per gene."
    )
    parser.add_argument(
        "--parsed", required=True, help="Parsed gene table from gbparse.py"
    )
    parser.add_argument(
        "--summary", required=True, help="Gene count summary from gbparse.py"
    )
    parser.add_argument(
        "--min_seq",
        type=int,
        default=5,
        help="Minimum sequence count per gene (default 5)",
    )
    parser.add_argument(
        "--outdir", default=".", help="Output directory (default current directory)"
    )
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    ranked = read_summary(args.summary)
    selected = set()
    for gene_type in BATCH:
        genes = ranked.get(gene_type, [])
        kept = count_kept([count for count, _ in genes], args.min_seq, BATCH[gene_type])
        for _, gene in genes[:kept]:
            selected.add((gene_type, gene))
        print(f"INFO: {kept} {gene_type} gene(s) selected", file=sys.stderr)

    write_gene_fastas(args.parsed, selected, args.outdir)


if __name__ == "__main__":
    main()
