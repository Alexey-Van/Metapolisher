#!/usr/bin/env python3
"""Split original FASTQ reads by HP tags in a WhatsHap-haplotagged BAM."""

from __future__ import annotations

import argparse
import gzip
import sys
from itertools import zip_longest

import pysam


def read_key(name: str) -> str:
    key = name.split()[0]
    return key[:-2] if key.endswith(("/1", "/2")) else key


def load_haplotypes(bam_path: str) -> dict[str, int]:
    haplotypes: dict[str, int] = {}
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for record in bam.fetch(until_eof=True):
            if record.is_unmapped or record.is_secondary or record.is_supplementary:
                continue
            if not record.has_tag("HP"):
                continue
            hp = record.get_tag("HP")
            if hp not in (1, 2):
                continue
            key = read_key(record.query_name)
            previous = haplotypes.get(key)
            if previous is not None and previous != hp:
                raise ValueError(f"Read {key!r} has conflicting HP tags {previous} and {hp}")
            haplotypes[key] = hp
    if not haplotypes:
        raise ValueError(f"No primary alignments with HP=1/2 found in {bam_path}")
    return haplotypes


def write_fastq(handle, read: pysam.FastxRecord) -> None:
    if read.quality is None:
        raise ValueError(f"Input {read.name!r} is not FASTQ or has no qualities")
    header = read.name + (f" {read.comment}" if read.comment else "")
    handle.write(f"@{header}\n{read.sequence}\n+\n{read.quality}\n")


def gzip_output(path: str):
    return gzip.open(path, "wt", newline="")


def split_long(args, haplotypes: dict[str, int]) -> list[int]:
    counts = [0, 0]
    with gzip_output(f"{args.out_prefix}.hap1.fastq.gz") as h1, \
         gzip_output(f"{args.out_prefix}.hap2.fastq.gz") as h2:
        handles = {1: h1, 2: h2}
        for path in args.reads:
            with pysam.FastxFile(path) as fastq:
                for read in fastq:
                    hp = haplotypes.get(read_key(read.name))
                    if hp in (1, 2):
                        write_fastq(handles[hp], read)
                        counts[hp - 1] += 1
    return counts


def split_wgs(args, haplotypes: dict[str, int]) -> list[int]:
    if len(args.r1) != len(args.r2):
        raise ValueError(f"R1/R2 input counts differ: {len(args.r1)} vs {len(args.r2)}")
    counts = [0, 0]
    names = [
        f"{args.out_prefix}.hap1.R1.fastq.gz", f"{args.out_prefix}.hap1.R2.fastq.gz",
        f"{args.out_prefix}.hap2.R1.fastq.gz", f"{args.out_prefix}.hap2.R2.fastq.gz",
    ]
    with gzip_output(names[0]) as h1r1, gzip_output(names[1]) as h1r2, \
         gzip_output(names[2]) as h2r1, gzip_output(names[3]) as h2r2:
        handles = {1: (h1r1, h1r2), 2: (h2r1, h2r2)}
        for path1, path2 in zip(args.r1, args.r2):
            with pysam.FastxFile(path1) as r1, pysam.FastxFile(path2) as r2:
                for read1, read2 in zip_longest(r1, r2):
                    if read1 is None or read2 is None:
                        raise ValueError(f"R1/R2 record counts differ in {path1} and {path2}")
                    key1, key2 = read_key(read1.name), read_key(read2.name)
                    if key1 != key2:
                        raise ValueError(f"Mate names differ: {read1.name!r} and {read2.name!r}")
                    hp1, hp2 = haplotypes.get(key1), haplotypes.get(key2)
                    if hp1 in (1, 2) and hp2 in (1, 2) and hp1 != hp2:
                        raise ValueError(f"Pair {key1!r} has conflicting HP tags {hp1} and {hp2}")
                    hp = hp1 if hp1 in (1, 2) else hp2
                    if hp in (1, 2):
                        out1, out2 = handles[hp]
                        write_fastq(out1, read1)
                        write_fastq(out2, read2)
                        counts[hp - 1] += 1
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--reads", nargs="+")
    parser.add_argument("--r1", nargs="+")
    parser.add_argument("--r2", nargs="+")
    parser.add_argument("--out-prefix", required=True)
    args = parser.parse_args()
    is_long = args.reads is not None
    is_wgs = args.r1 is not None or args.r2 is not None
    if is_long == is_wgs or (is_wgs and (args.r1 is None or args.r2 is None)):
        parser.error("supply either --reads or both --r1 and --r2")
    try:
        haplotypes = load_haplotypes(args.bam)
        counts = split_long(args, haplotypes) if is_long else split_wgs(args, haplotypes)
        if not all(counts):
            raise ValueError(f"no reads assigned to at least one haplotype (hap1={counts[0]}, hap2={counts[1]})")
        print(f"Assigned hap1={counts[0]} hap2={counts[1]} read(s)", file=sys.stderr)
    except (OSError, ValueError, pysam.SamtoolsError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
