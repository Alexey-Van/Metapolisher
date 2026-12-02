#!/usr/bin/env python3
"""Orient WhatsHap phase blocks against an external phased VCF anchor."""

from __future__ import annotations

import argparse
import sys

import pysam


def sample_name(vcf: pysam.VariantFile, requested: str | None) -> str:
    names = list(vcf.header.samples)
    if requested:
        if requested not in names:
            raise ValueError(f"Sample {requested!r} is absent from {vcf.filename}")
        return requested
    if len(names) != 1:
        raise ValueError(f"Expected a single-sample VCF or --sample, found {len(names)} in {vcf.filename}")
    return names[0]


def variant_key(record: pysam.VariantRecord) -> tuple[str, int, str, str] | None:
    if len(record.alleles) != 2 or not record.ref or not record.alts:
        return None
    return record.contig, record.start, record.ref, record.alts[0]


def block_key(record: pysam.VariantRecord, sample: str) -> tuple[str, str]:
    phase_set = record.samples[sample].get("PS")
    return record.contig, str(phase_set) if phase_set is not None else "unassigned"


def anchor_relation(
    record: pysam.VariantRecord,
    sample: str,
    anchor_haplotypes: dict[tuple[str, int, str, str], tuple[int, int]],
) -> int | None:
    call = record.samples[sample]
    gt = call.get("GT")
    key = variant_key(record)
    anchor_gt = anchor_haplotypes.get(key) if key else None
    if not (gt and len(gt) == 2 and None not in gt and gt[0] != gt[1] and call.phased and anchor_gt):
        return None
    return int(tuple(gt) != anchor_gt)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phased", required=True, help="WhatsHap-phased candidate VCF")
    parser.add_argument("--anchor", required=True, help="External phased VCF in the same reference coordinates")
    parser.add_argument("--output", required=True)
    parser.add_argument("--sample", help="Sample name if either VCF contains more than one sample")
    args = parser.parse_args()

    try:
        with pysam.VariantFile(args.anchor) as anchor:
            anchor_sample = sample_name(anchor, args.sample)
            anchor_haplotypes: dict[tuple[str, int, str, str], tuple[int, int]] = {}
            for record in anchor:
                key = variant_key(record)
                if key is None:
                    continue
                call = record.samples[anchor_sample]
                gt = call.get("GT")
                if gt and len(gt) == 2 and None not in gt and gt[0] != gt[1] and call.phased:
                    anchor_haplotypes[key] = (gt[0], gt[1])

            # Seed each phase block with its first shared anchor, so records
            # preceding that anchor inherit the same orientation.
            initial_flip: dict[tuple[str, str], int] = {}
            anchor_votes = 0
            with pysam.VariantFile(args.phased) as phase_for_seed:
                phased_sample = sample_name(phase_for_seed, args.sample)
                for record in phase_for_seed:
                    relation = anchor_relation(record, phased_sample, anchor_haplotypes)
                    block = block_key(record, phased_sample)
                    if relation is not None:
                        anchor_votes += 1
                        initial_flip.setdefault(block, relation)

            if not initial_flip:
                raise ValueError(
                    "No shared phased heterozygous SNVs were found between the WhatsHap VCF and anchor. "
                    "Check that --phase_reference and --phase_vcf use the same coordinates and contig names."
                )

            with pysam.VariantFile(args.phased) as phased:
                header = phased.header.copy()
                output = pysam.VariantFile(args.output, "wz", header=header)
                block_flip = dict(initial_flip)
                applied_records = 0
                try:
                    for record in phased:
                        block = block_key(record, phased_sample)
                        relation = anchor_relation(record, phased_sample, anchor_haplotypes)
                        if relation is not None:
                            block_flip[block] = relation
                        call = record.samples[phased_sample]
                        gt = call.get("GT")
                        if block_flip.get(block, 0) and gt and len(gt) == 2 and None not in gt and call.phased:
                            call["GT"] = (gt[1], gt[0])
                            applied_records += 1
                        output.write(record)
                finally:
                    output.close()
        print(
            f"Used {anchor_votes} shared phased SNVs as anchors; reoriented {applied_records} records",
            file=sys.stderr,
        )
    except (OSError, ValueError, pysam.SamtoolsError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
