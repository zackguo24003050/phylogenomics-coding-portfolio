# Phylogenomics coding portfolio

Selected Python and C code from my research work, shared **solely as a coding portfolio for academic applications**. The examples show interval processing, reproducible sampling, input validation, and a small extension to an existing scientific program.

The associated manuscript is in preparation. **Study data and study-specific analysis details are withheld until publication.** This repository contains no study sequences, genomic coordinates, sample identifiers, analysis control files, fitted parameter tables, MCMC samples, or research run history. It is a selection of general-purpose tools, not a reproduction package for the study.

[Read the one-page research abstract](abstract/Abstract.pdf). This is an abstract-only document, not the full manuscript.

## Python scripts

All scripts use the Python standard library and run with Python 3.10 or later.

| File | What it does |
| --- | --- |
| [select_loci.py](scripts/select_loci.py) | Reads eligible BED intervals, centers and caps long intervals, and uses earliest-finish interval scheduling to select loci separated by a requested gap. |
| [sample_stratified_loci.py](scripts/sample_stratified_loci.py) | Allocates sample counts among chromosomes using proportional quotas, then draws one locus from each positional stratum with a supplied random seed. |
| [validate_loci.py](scripts/validate_loci.py) | Checks locus lengths, spacing, count, and containment within the source partition. |

These are standalone extracts of the research utilities. Study-specific defaults and orchestration have been removed. The interval-selection extract contains the base selection algorithm only. Parameters in the example below are invented for demonstration.

### Run a small synthetic example

BED coordinates are zero-based and half-open. Supply a partition with non-overlapping intervals. The selector expects numeric chromosome labels in numeric order, followed by other labels alphabetically; intervals within each chromosome must be sorted by start position.

```sh
mkdir -p demo-output
printf 'toyA\t0\t30\ntoyA\t40\t70\ntoyA\t80\t140\ntoyB\t0\t25\ntoyB\t50\t75\n' > demo-output/partition.bed

python3 scripts/select_loci.py \
  --bed demo-output/partition.bed \
  --output demo-output/candidates.bed --summary demo-output/selection.tsv \
  --min-length 20 --max-length 40 --gap 15

python3 scripts/sample_stratified_loci.py \
  --input demo-output/candidates.bed \
  --output demo-output/sample.bed --summary demo-output/sampling.tsv \
  --target 3 --seed 7

python3 scripts/validate_loci.py \
  --partition demo-output/partition.bed --loci demo-output/sample.bed \
  --min-length 20 --max-length 40 --gap 15 --expected 3
```

The selector writes seven columns: chromosome, start, end, length, partition label, selection description, and gap. The sampler preserves these rows and records its allocations and selected indices in a separate summary. Strata contain nearly equal numbers of candidate loci; they are not equal-width genomic regions.

Run the synthetic Python tests with:

```sh
python3 -m unittest discover -s tests -v
```

## C extension: optional initial values in BPP

[shape_initializer.h](c/shape_initializer.h) adds an opt-in reader for node-specific starting values of population-size parameters (`theta`) and node ages (`tau`). It checks node labels, parameter coverage, positive values, age order, and shared-age constraints before sampling starts.

The extension changes initial values only. It does not introduce bounds on posterior sampling or change prior densities, likelihoods, or proposal rules. It is restricted to undated, fixed-topology MSC-I analyses with independently estimated population-size parameters and unidirectional introgression events. It is an experimental extension, not an official BPP feature.

[build_initializer.py](c/build_initializer.py) checks the supported upstream source, copies it to a separate directory, inserts two integration points, and compiles the modified program. The original source directory stays unchanged. No study starting values, model tree, or compiled executable are included.

See [C build instructions and attribution](c/README.md).

## Future directions

I hope to explore user-specified bounds on parameter priors and more flexible ways to incorporate information from the literature, initially focusing on divergence and introgression times. This could include both bounded priors and informative distributions that express uncertainty in published estimates. The aim would be to incorporate external evidence into joint inference and assess how sensitive the results are to those prior choices. This is a proposed extension; the current code only controls starting values.

## Scope and attribution

The scripts were developed and refined during my research, with AI-assisted coding and review. I am responsible for checking their behavior and the material shared here.

The C extension builds on [BPP](https://github.com/bpp/bpp), developed by Tomas Flouri, Bruce Rannala, Ziheng Yang and contributors; its licensing information is in [c/README.md](c/README.md). The abstract retains its manuscript authorship and is not covered by the code license.
