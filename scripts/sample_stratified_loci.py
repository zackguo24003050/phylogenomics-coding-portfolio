#!/usr/bin/env python3
"""Draw a reproducible chromosome- and position-stratified locus sample.

The chromosome quota is proportional to the number of candidates. Within a
chromosome, position-sorted candidates form nearly equal-count strata, not
equal-width genomic regions. Draw one locus per stratum with ``--seed``.
"""

import argparse
import math
import random
from collections import defaultdict
from pathlib import Path


def chrom_key(chrom):
    """Sort numbered chromosomes numerically, then other labels such as X."""
    return (0, int(chrom)) if chrom.isdigit() else (1, chrom)


def proportional_quotas(counts, target):
    """Allocate whole-number shares, then distribute the remaining slots."""
    total = sum(counts.values())
    if target <= 0 or target > total:
        raise ValueError("target must be between 1 and the number of candidates")
    # Weights are candidate counts, not chromosome lengths or callable bp.
    exact_quotas = {chrom: target * count / total for chrom, count in counts.items()}
    quotas = {chrom: math.floor(value) for chrom, value in exact_quotas.items()}
    remaining = target - sum(quotas.values())
    # Largest fractional remainders win; chromosome order breaks ties.
    order = sorted(
        counts,
        key=lambda chrom: (
            -(exact_quotas[chrom] - quotas[chrom]),
            chrom_key(chrom),
        ),
    )
    for chrom in order[:remaining]:
        quotas[chrom] += 1
    if sum(quotas.values()) != target:
        raise RuntimeError("quota allocation did not sum to target")
    return quotas, exact_quotas


def main():
    """Sample the requested number of loci and record their source indices."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--target", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    args = parser.parse_args()

    candidates_by_chrom = defaultdict(list)
    with open(args.input) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 7:
                raise ValueError("Locus line %d has fewer than seven fields" % line_number)
            start, end, retained = int(fields[1]), int(fields[2]), int(fields[3])
            if end <= start or retained != end - start:
                raise ValueError("Invalid locus at line %d" % line_number)
            # Retain the full row so selected loci keep all BED metadata.
            candidates_by_chrom[fields[0]].append((start, end, line))

    # Each chromosome's strata follow position order.
    for chrom in candidates_by_chrom:
        candidates_by_chrom[chrom].sort(key=lambda row: (row[0], row[1]))
    counts = {chrom: len(rows) for chrom, rows in candidates_by_chrom.items()}
    quotas, exact_quotas = proportional_quotas(counts, args.target)
    # One RNG serves all chromosomes; ordering and draw count must stay fixed.
    rng = random.Random(args.seed)

    selected = []
    chromosome_stats = []
    for chrom in sorted(candidates_by_chrom, key=chrom_key):
        rows = candidates_by_chrom[chrom]
        quota = quotas[chrom]
        indices = []
        for stratum in range(quota):
            # Disjoint [lo, hi) slices prevent drawing the same index twice.
            lo = stratum * len(rows) // quota
            hi = (stratum + 1) * len(rows) // quota
            if hi <= lo:
                raise RuntimeError("Empty stratum for chromosome %s" % chrom)
            indices.append(rng.randrange(lo, hi))
        if len(set(indices)) != quota:
            raise RuntimeError("Duplicate selection index for chromosome %s" % chrom)
        selected.extend(rows[index] for index in indices)
        chromosome_stats.append(
            (
                chrom,
                len(rows),
                exact_quotas[chrom],
                quota,
                sum(rows[index][1] - rows[index][0] for index in indices),
                # One-based indices within this chromosome's sorted candidates.
                ",".join(str(index + 1) for index in indices),
            )
        )

    # Keep chromosome/start order for downstream interval scans.
    selected.sort(key=lambda row: (chrom_key(row[2].split("\t", 1)[0]), row[0], row[1]))
    if len(selected) != args.target:
        raise RuntimeError("Expected %d selected loci, got %d" % (args.target, len(selected)))

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("".join(row[2] for row in selected))
    with Path(args.summary).open("w") as handle:
        handle.write(
            "chrom\tavailable\texact_quota\tselected\tselected_bp\t"
            "source_indices_1based\n"
        )
        for row in chromosome_stats:
            handle.write(
                "%s\t%d\t%.8f\t%d\t%d\t%s\n"
                % row
            )
        handle.write(
            "TOTAL\t%d\t%.8f\t%d\t%d\tNA\n"
            % (
                sum(row[1] for row in chromosome_stats),
                sum(row[2] for row in chromosome_stats),
                sum(row[3] for row in chromosome_stats),
                sum(row[4] for row in chromosome_stats),
            )
        )

    print(
        "%s: selected %d loci with chromosome/position stratification; seed=%d"
        % (output, len(selected), args.seed)
    )


# Run only when called as a script, not when imported.
if __name__ == "__main__":
    main()
