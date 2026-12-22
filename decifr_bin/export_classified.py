#!/usr/bin/env python3
"""Export C reads with a nonzero taxid from the final assignment table."""
import argparse
import csv
import gzip
from pathlib import Path


def export(reads, assignments, output, summary, sample):
    decisions = {}
    reclassified = 0
    with open(assignments, "rb") as handle:
        for number, line in enumerate(handle, 1):
            cols = line.rstrip(b"\r\n").split(b"\t")
            if len(cols) < 3 or cols[0] not in (b"C", b"U") or not cols[1]:
                raise ValueError(f"Malformed assignment on line {number}")
            rid = cols[1]
            if rid in decisions:
                raise ValueError(f"Duplicate assignment for {rid!r}")
            try:
                taxid = int(cols[2])
            except ValueError as exc:
                raise ValueError(f"Invalid taxid on line {number}") from exc
            if taxid < 0:
                raise ValueError(f"Negative taxid on line {number}")
            # Minimap2 may reset the taxid to zero after its identity/coverage
            # filters without changing the original C/U flag.
            selected = cols[0] == b"C" and taxid > 0
            reclassified += int(cols[0] == b"C" and taxid == 0)
            decisions[rid] = selected

    seen = set()
    exported = 0
    with gzip.open(reads, "rb") as src, gzip.open(output, "wb") as dst:
        while True:
            header = src.readline()
            if not header:
                break
            seq, plus, qual = src.readline(), src.readline(), src.readline()
            if (not header.startswith(b"@") or not plus.startswith(b"+")
                    or not seq or not qual
                    or len(seq.rstrip(b"\r\n")) != len(qual.rstrip(b"\r\n"))):
                raise ValueError("Invalid or truncated FASTQ record")
            fields = header[1:].split()
            if not fields:
                raise ValueError("Empty read identifier")
            rid = fields[0]
            if rid in seen:
                raise ValueError(f"Duplicate FASTQ identifier {rid!r}")
            if rid not in decisions:
                raise ValueError(f"FASTQ read missing an assignment: {rid!r}")
            seen.add(rid)
            if decisions[rid]:
                dst.writelines((header, seq, plus, qual))
                exported += 1

    missing = decisions.keys() - seen
    if missing:
        raise ValueError(f"{len(missing)} assignment IDs missing from FASTQ")
    expected = sum(decisions.values())
    if expected != exported:
        raise ValueError(f"Expected {expected} classified reads, exported {exported}")

    with open(summary, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "screened_reads", "classified_reads",
                         "unclassified_reads", "c_flag_zero_taxid", "exported_reads",
                         "missing_ids"])
        writer.writerow([sample, len(seen), expected, len(seen)-expected,
                         reclassified, exported, 0])
    print(f"{sample}: {exported}/{len(seen)} screened reads exported")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reads", required=True)
    parser.add_argument("--assignments", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--sample", required=True)
    args = parser.parse_args()
    export(args.reads, args.assignments, args.output, args.summary, args.sample)


if __name__ == "__main__":
    main()
