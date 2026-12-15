#!/usr/bin/env python3
"""Select the source accessions to download for one taxon.

If --max_ref is well below the number of accessions found, feature tables are
fetched and accessions are ranked by their number of gene features, so the most
annotated records are kept. Accessions without any gene feature are dropped.
Otherwise the first --max_ref accessions are used in search order.
"""

import argparse
import os
import re
import shutil
import sys
import tempfile

from fetch_records import fetch_chunks, read_ids

HEADER_ACC = re.compile(r"\|([^|]+)\|")


def count_gene_features(ft_file):
    counts = {}
    acc = None
    with open(ft_file) as fh:
        for line in fh:
            if line.startswith(">Feature"):
                match = HEADER_ACC.search(line)
                acc = match.group(1) if match else None
            elif acc is not None:
                fields = line.rstrip("\n").split("\t")
                if len(fields) > 2 and fields[2] == "gene":
                    counts[acc] = counts.get(acc, 0) + 1
    return counts


def select_accessions(accessions, max_ref, jobs, delay):
    if max_ref >= len(accessions) // 2:
        return accessions[:max_ref]
    work_dir = tempfile.mkdtemp(prefix="select_refs_")
    try:
        ft_file = os.path.join(work_dir, "features.ft")
        failed = fetch_chunks(accessions, "ft", ft_file, jobs=jobs, delay=delay)
        if failed:
            print(
                f"WARN: {failed} feature table chunk(s) skipped; their records cannot be ranked",
                file=sys.stderr,
            )
        counts = count_gene_features(ft_file)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)
    ranked = sorted(counts.items(), key=lambda item: -item[1])
    return [acc for acc, _ in ranked][:max_ref]


def main():
    parser = argparse.ArgumentParser(
        description="Select up to --max_ref source accessions, preferring records with more genes."
    )
    parser.add_argument(
        "--accessions", required=True, help="Accessions from search, one per line"
    )
    parser.add_argument(
        "--max_ref",
        type=int,
        required=True,
        help="Maximum number of accessions to keep",
    )
    parser.add_argument(
        "--out", required=True, help="Output file of selected accessions"
    )
    parser.add_argument(
        "--jobs", type=int, default=3, help="Parallel requests (default 3)"
    )
    parser.add_argument(
        "--delay",
        type=float,
        default=1.0,
        help="Minimum seconds between request starts (default 1)",
    )
    args = parser.parse_args()

    accessions = read_ids(args.accessions)
    if not accessions:
        print("ERROR: no accessions found for this query", file=sys.stderr)
        sys.exit(1)
    print(f"INFO: {len(accessions)} accessions found", file=sys.stderr)

    selected = select_accessions(accessions, args.max_ref, args.jobs, args.delay)
    if not selected:
        print("ERROR: no accessions with gene features were found", file=sys.stderr)
        sys.exit(1)
    with open(args.out, "w") as out:
        out.write("".join(f"{acc}\n" for acc in selected))
    print(f"INFO: selected {len(selected)} accessions", file=sys.stderr)


if __name__ == "__main__":
    main()
