#!/usr/bin/env python3
"""Select spaced loci from sorted BED intervals, without reading sequence data.

Coordinates are zero-based and half-open. Each source interval contributes at
most one candidate. Long candidates are centered and capped at --max-length.
"""

import argparse
from collections import defaultdict
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bed", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--min-length", type=int, required=True)
    parser.add_argument("--max-length", type=int, required=True)
    parser.add_argument("--gap", type=int, required=True)
    parser.add_argument("--partition-label", default="partition")
    select_base(parser.parse_args(), parser)


def select_base(args, parser):
    """Center long candidates, then keep an earliest-ending spaced set."""
    if not 1 <= args.min_length <= args.max_length:
        parser.error("require 1 <= --min-length <= --max-length")
    if args.gap < 0:
        parser.error("--gap must be non-negative")

    candidates_by_chrom = defaultdict(list)
    previous_sort_key = None
    with open(args.bed) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 3:
                raise ValueError(
                    "BED line %d has fewer than three fields" % line_number
                )
            chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            if start < 0 or end <= start:
                raise ValueError("Invalid BED interval at line %d" % line_number)
            sort_key = (chrom_key(chrom), start, end)
            if previous_sort_key is not None and sort_key < previous_sort_key:
                raise ValueError("Input BED must be chromosome/start sorted")
            previous_sort_key = sort_key
            length = end - start
            if length < args.min_length:
                continue
            if length > args.max_length:
                # A centered cap makes selection independent of variant data.
                start = (start + end - args.max_length) // 2
                end = start + args.max_length
            candidates_by_chrom[chrom].append((start, end))

    selected = []
    chromosome_stats = []
    for chrom in sorted(candidates_by_chrom, key=chrom_key):
        # Earliest-ending candidates leave the most room for later loci.
        candidates = sorted(
            candidates_by_chrom[chrom], key=lambda value: (value[1], value[0])
        )
        kept = []
        previous_end = None
        for start, end in candidates:
            # Measure the gap from the last kept locus, not the last candidate.
            if previous_end is None or start - previous_end >= args.gap:
                kept.append((start, end))
                previous_end = end
        selected.extend((chrom, start, end) for start, end in kept)
        chromosome_stats.append(
            (
                chrom,
                len(candidates),
                len(kept),
                sum(end - start for start, end in kept),
            )
        )

    selected.sort(key=lambda value: (chrom_key(value[0]), value[1], value[2]))
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    # Downstream tools use the length column and preserve the metadata columns.
    with output.open("w") as handle:
        for chrom, start, end in selected:
            length = end - start
            handle.write(
                "%s\t%d\t%d\t%d\t%s\tcontiguous_%d_%d_gap%d\t%d\n"
                % (
                    chrom,
                    start,
                    end,
                    length,
                    args.partition_label,
                    args.min_length,
                    args.max_length,
                    args.gap,
                    args.gap,
                )
            )

    with Path(args.summary).open("w") as handle:
        handle.write("chrom\teligible_before_gap\tselected\tselected_bp\n")
        for row in chromosome_stats:
            handle.write("\t".join(map(str, row)) + "\n")
        handle.write(
            "TOTAL\t%d\t%d\t%d\n"
            % (
                sum(row[1] for row in chromosome_stats),
                sum(row[2] for row in chromosome_stats),
                sum(row[3] for row in chromosome_stats),
            )
        )

    print(
        "%s: %d contiguous loci, %d bp; length=%d-%d; gap>=%d"
        % (
            output,
            len(selected),
            sum(end - start for _, start, end in selected),
            args.min_length,
            args.max_length,
            args.gap,
        )
    )


def chrom_key(chrom):
    """Sort numeric chromosome labels first, then other labels alphabetically."""
    return (0, int(chrom)) if chrom.isdigit() else (1, chrom)


if __name__ == "__main__":
    main()
