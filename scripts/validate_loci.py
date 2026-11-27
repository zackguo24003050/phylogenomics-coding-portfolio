#!/usr/bin/env python3
"""Check that selected loci obey the partition, length, gap, and count rules."""

import argparse
from collections import defaultdict


def read_intervals(path):
    """Read BED coordinates, grouped by chromosome and sorted by position."""
    intervals_by_chrom = defaultdict(list)
    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            # Ignore extra BED columns; this check only needs coordinates.
            chrom, start, end = line.split()[:3]
            intervals_by_chrom[chrom].append((int(start), int(end)))
    for chrom in intervals_by_chrom:
        intervals_by_chrom[chrom].sort()
    return intervals_by_chrom


def main():
    """Check selected loci against their source partition and requested limits."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--partition", required=True)
    parser.add_argument("--loci", required=True)
    parser.add_argument("--min-length", type=int, required=True)
    parser.add_argument("--max-length", type=int, required=True)
    parser.add_argument("--gap", type=int, required=True)
    parser.add_argument("--expected", type=int)
    args = parser.parse_args()

    partition = read_intervals(args.partition)
    loci = read_intervals(args.loci)
    errors = []
    count = 0
    total_bp = 0
    for chrom, rows in loci.items():
        partition_rows = partition.get(chrom, [])
        pointer = 0
        previous_end = None
        for start, end in rows:
            count += 1
            # BED intervals include start and exclude end.
            length = end - start
            total_bp += length
            if not args.min_length <= length <= args.max_length:
                errors.append("invalid length on %s:%d-%d" % (chrom, start, end))
            if previous_end is not None and start - previous_end < args.gap:
                errors.append("gap below %d on %s:%d-%d" % (args.gap, chrom, start, end))
            previous_end = end
            # Sorted loci let us scan the partition forward without restarting.
            while pointer < len(partition_rows) and partition_rows[pointer][1] <= start:
                pointer += 1
            # A locus must fit one interval; it cannot bridge an excluded gap.
            if pointer == len(partition_rows) or not (
                partition_rows[pointer][0] <= start and end <= partition_rows[pointer][1]
            ):
                errors.append(
                    "locus outside one contiguous partition interval: %s:%d-%d"
                    % (chrom, start, end)
                )

    # Some stages also require an exact number of loci.
    if args.expected is not None and count != args.expected:
        errors.append("expected %d loci, found %d" % (args.expected, count))
    if errors:
        # Limit displayed errors so a bad input does not flood the terminal.
        raise SystemExit("VALIDATION FAILED\n" + "\n".join(errors[:100]))
    print(
        "VALIDATION PASSED: %d loci; %d bp; length=%d-%d; gap>=%d; all loci contained in the partition"
        % (count, total_bp, args.min_length, args.max_length, args.gap)
    )


if __name__ == "__main__":
    main()
