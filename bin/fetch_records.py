#!/usr/bin/env python3
"""Fetch NCBI nuccore records with efetch in chunks.

Chunks are requested in parallel, and request starts are spaced by --delay
seconds to respect NCBI rate limits. GenBank chunks must start with a LOCUS
line and end with '//'; failed chunks are retried. Chunks are written in
input order. Chunks that still fail are skipped with a warning.
"""

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor


class RateLimiter:
    """Reserve request start times so consecutive starts are at least `interval` seconds apart."""

    def __init__(self, interval):
        self.interval = interval
        self.lock = threading.Lock()
        self.next_start = 0.0

    def wait(self):
        with self.lock:
            now = time.monotonic()
            start = max(now, self.next_start)
            self.next_start = start + self.interval
        if start > now:
            time.sleep(start - now)


def read_ids(path):
    with open(path) as fh:
        return [line.strip() for line in fh if line.strip()]


def run_efetch(ids, fmt, out_path):
    cmd = ["efetch", "-db", "nuccore", "-format", fmt, "-id", ",".join(ids)]
    with open(out_path, "w") as out:
        proc = subprocess.run(cmd, stdout=out, stderr=subprocess.PIPE, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"efetch exited with {proc.returncode}: {proc.stderr.strip()}"
        )


def is_valid_genbank(path):
    first = last = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line:
                if first is None:
                    first = line
                last = line
    return first is not None and first.startswith("LOCUS") and last.startswith("//")


def fetch_chunks(ids, fmt, out_path, chunk_size=1000, jobs=3, delay=1.0, retries=1):
    """Fetch `ids` into `out_path` in input order. Returns the number of chunks that failed."""
    batches = [ids[i : i + chunk_size] for i in range(0, len(ids), chunk_size)]
    limiter = RateLimiter(delay)
    work_dir = tempfile.mkdtemp(
        prefix="fetch_chunks_", dir=os.path.dirname(os.path.abspath(out_path))
    )

    def fetch_one(index):
        part = os.path.join(work_dir, f"{index}.part")
        for attempt in range(1, retries + 2):
            limiter.wait()
            try:
                run_efetch(batches[index], fmt, part)
                if fmt != "gb" or is_valid_genbank(part):
                    return part
                reason = "output is not a complete GenBank record set"
            except (RuntimeError, OSError) as err:
                reason = str(err)
            print(
                f"WARN: chunk {index + 1}/{len(batches)} attempt {attempt} failed: {reason}",
                file=sys.stderr,
            )
        return None

    try:
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            parts = list(pool.map(fetch_one, range(len(batches))))
        failed = 0
        with open(out_path, "w") as out:
            for part in parts:
                if part is None:
                    failed += 1
                    continue
                with open(part) as fh:
                    shutil.copyfileobj(fh, out)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)
    return failed


def main():
    parser = argparse.ArgumentParser(
        description="Fetch NCBI nuccore records in chunks with efetch."
    )
    parser.add_argument("--ids", required=True, help="File with one accession per line")
    parser.add_argument(
        "--format",
        required=True,
        choices=["gb", "ft"],
        help="efetch format: gb (GenBank) or ft (feature table)",
    )
    parser.add_argument("--out", required=True, help="Output file")
    parser.add_argument(
        "--chunk", type=int, default=1000, help="IDs per efetch request (default 1000)"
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
    parser.add_argument(
        "--retries", type=int, default=1, help="Retries for a failed chunk (default 1)"
    )
    args = parser.parse_args()

    ids = read_ids(args.ids)
    print(f"INFO: fetching {len(ids)} {args.format} records", file=sys.stderr)
    failed = fetch_chunks(
        ids,
        args.format,
        args.out,
        chunk_size=args.chunk,
        jobs=args.jobs,
        delay=args.delay,
        retries=args.retries,
    )
    if failed:
        print(
            f"WARN: {failed} chunk(s) could not be downloaded and were skipped",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
