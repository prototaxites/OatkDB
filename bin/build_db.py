#!/usr/bin/env python3
"""Assemble a gene HMM database (.fam) and its summary from per-gene HMM profiles.

Each input is named TYPE.GENE.hmm. The gene type comes from the file name; the
gene name and sequence count come from the NAME and NSEQ lines of the profile.
Profiles with fewer than --min_seq sequences are dropped. Profiles are sorted by
type and name, and the summary lists them with columns #Type, Gene, Name, NSEQ.
"""

import argparse
import os
import sys


def read_profile(path):
    name = nseq = None
    with open(path) as fh:
        for line in fh:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "NAME" and len(fields) > 1:
                name = fields[1]
            elif fields[0] == "NSEQ" and len(fields) > 1:
                nseq = int(fields[1])
            if name is not None and nseq is not None:
                break
    if name is None or nseq is None:
        raise ValueError(f"{path}: missing NAME or NSEQ line")
    return name, nseq


def main():
    parser = argparse.ArgumentParser(
        description="Build an HMM database (.fam) and summary from per-gene HMM profiles."
    )
    parser.add_argument("--fam", required=True, help="Output HMM database file")
    parser.add_argument("--summary", required=True, help="Output summary file")
    parser.add_argument(
        "--min_seq",
        type=int,
        default=5,
        help="Minimum NSEQ to include a profile (default 5)",
    )
    parser.add_argument(
        "hmms", nargs="+", help="Per-gene HMM profiles named TYPE.GENE.hmm"
    )
    args = parser.parse_args()

    profiles = []
    for path in args.hmms:
        gene_type = os.path.basename(path).split(".", 1)[0]
        name, nseq = read_profile(path)
        if nseq >= args.min_seq:
            profiles.append((gene_type, name, nseq, path))
        else:
            print(
                f"INFO: dropping {gene_type} {name}: NSEQ {nseq} < {args.min_seq}",
                file=sys.stderr,
            )

    if not profiles:
        print("ERROR: no HMM profile passed the --min_seq filter", file=sys.stderr)
        sys.exit(1)

    profiles.sort(key=lambda item: (item[0], item[1]))
    with open(args.fam, "w") as fam, open(args.summary, "w") as summary:
        summary.write("#Type\tGene\tName\tNSEQ\n")
        for gene_type, name, nseq, path in profiles:
            with open(path) as hmm:
                fam.write(hmm.read())
            summary.write(f"{gene_type}\t{name}\t{name}\t{nseq}\n")
    print(f"INFO: {len(profiles)} profile(s) written to {args.fam}", file=sys.stderr)


if __name__ == "__main__":
    main()
