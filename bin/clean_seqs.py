#!/usr/bin/env python3
"""Clean extracted gene sequences before outlier removal and alignment.

Sequences are uppercased and kept only if all of these hold:
  - the length, ignoring N (nucleotide) or X (protein), lies between one third
    and three times the mean input length;
  - the sequence uses the expected alphabet;
  - it is not a duplicate of another kept sequence from the same accession.

Headers are kept as in the input. If fewer than --min_seq sequences remain,
the output file is written empty.
"""

import argparse
import re
import sys

from Bio import SeqIO

NT_ALPHABET = re.compile(r"[ACGTURYWSKMDVHBN]+")
AA_ALPHABET = re.compile(r"[ARNDCQEGHILKMFPSTWYVXBZJ.]+")


def clean_records(records, protein, min_seq):
    if not records:
        return []
    mean_len = int(sum(len(rec.seq) for rec in records) / len(records))
    low, high = mean_len // 3, mean_len * 3
    alphabet = AA_ALPHABET if protein else NT_ALPHABET
    ambiguous = "X" if protein else "N"

    kept = []
    seen = set()
    for rec in records:
        seq = str(rec.seq).upper()
        core_len = len(seq.replace(ambiguous, ""))
        if not low <= core_len <= high:
            continue
        if not alphabet.fullmatch(seq):
            continue
        parts = rec.description.split(None, 1)
        accession = parts[1] if len(parts) > 1 else ""
        key = (accession, seq)
        if key in seen:
            continue
        seen.add(key)
        kept.append((rec.description, seq))

    if len(kept) < min_seq:
        return []
    return kept


def main():
    parser = argparse.ArgumentParser(
        description="Clean gene sequences: length, alphabet, and duplicate filtering."
    )
    parser.add_argument("input", help="Input FASTA file")
    parser.add_argument("output", help="Output FASTA file")
    parser.add_argument(
        "--protein", action="store_true", help="The input is protein sequences"
    )
    parser.add_argument(
        "--min_seq",
        type=int,
        default=5,
        help="Write no sequences if fewer remain (default 5)",
    )
    args = parser.parse_args()

    records = list(SeqIO.parse(args.input, "fasta"))
    kept = clean_records(records, args.protein, args.min_seq)
    with open(args.output, "w") as out:
        for description, seq in kept:
            out.write(f">{description}\n{seq}\n")
    print(f"INFO: {len(kept)} of {len(records)} sequences kept", file=sys.stderr)


if __name__ == "__main__":
    main()
