# Phylogenomics coding portfolio

Selected Python and C code from my research work, shared **solely as a coding portfolio for academic applications**. The examples show interval processing, reproducible sampling, input validation, and a small extension to an existing scientific program.

The associated manuscript is in preparation. **Study data and study-specific analysis details are withheld until publication.** This repository contains no study sequences, genomic coordinates, sample identifiers, analysis control files, fitted parameter tables, MCMC samples, or research run history. It is a selection of general-purpose tools, not a reproduction package for the study.

[Read the one-page research abstract](abstract/Abstract.pdf). This is an abstract-only document, not the full manuscript.

## Research overview

![Simplified tree showing ancient gene flow from modern-human ancestors to Neanderthals and recent gene flow in the reverse direction.](figures/two-events.svg?v=395d89f)

This illustration is deliberately simplified for public presentation while the manuscript is unpublished. It shows only the two directions of introgression; study-specific samples, detailed population relationships, parameter labels, dates and estimates are omitted. Branch lengths do not represent time.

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

My next planned step is to add **hard lower and upper bounds on particular event times in BPP**. Users would identify an event by its node label and specify the ages it is allowed to take. I would start with a fixed demographic network and a fixed clock rate. This feature is not yet implemented; the current C extension only sets starting values.

### Existing time prior

BPP's `tauprior` sets a gamma or inverse-gamma distribution for the root age: the oldest split in the model. For an inverse-gamma prior with parameters $\alpha$ and $\beta$, its mean is

$$
E[\tau_R]=\frac{\beta}{\alpha-1},\qquad \alpha>1.
$$

Changing these parameters changes the expected age and how widely ages are spread. However, this does not directly specify a minimum age for a particular introgression event. The other event times are related to the root and to each other through the model's time ordering. See the [BPP manual](https://bpp.github.io/bpp-manual/bpp-4-manual/#21-tauprior).

### Motivation and example: an introgression event cannot be too recent

This idea grew out of my analysis of Neanderthal-to-modern-human introgression. Some inferred event times appeared too recent to be biologically plausible. This led me to ask how an independently supported minimum age could be incorporated explicitly into the model. A bound on the time of that event would let me examine how this external information affects the jointly estimated demographic parameters.

Suppose independent evidence says an event happened **at least $T_{\min}$ years ago**. Because ages are measured backwards from today, this means setting a **minimum age**, or a lower bound on its $\tau$.

BPP measures time in expected substitutions per site. With a fixed clock rate $\mu_y$ per site per year, the conversion is

$$
\tau=\mu_y T,\qquad \tau\ge\mu_y T_{\min}.
$$

The rate and time must use matching units; a rate per generation also requires a generation-length conversion. See BPP's [time units](https://bpp.github.io/bpp-manual/bpp-4-manual/#model-parameters).

The proposed feature would give zero prior probability to ages below this limit. An upper bound could similarly exclude ages that are too old, or both bounds could define an allowed interval, $L\le\tau\le U$. Within the allowed region, the relative probabilities from the existing joint prior would be preserved. The model's other time-ordering rules would still apply.

These bounds would remain in force throughout sampling. Starting a chain at an older age alone cannot do this, because later MCMC updates can move it to younger ages. The equations illustrate the proposed feature without disclosing study-specific dates or settings.

### How I would implement it

1. **Let users name an event and set its limits.** Read a lower bound, an upper bound, or both, using the node labels in their model. Check that an allowed set of ages exists under both the bounds and the network's ordering rules.
2. **Start within those limits.** Initialize ages that satisfy both the new bounds and the model's existing rules.
3. **Enforce the limits throughout MCMC.** Reject proposed updates that move an age outside its allowed interval. This must cover both updates to individual ages and updates that scale several ages together. BPP has both kinds of update, so checking only the starting point or one function would not be enough. See the existing [tau updates](https://github.com/bpp/bpp/blob/4c48d9d96e9b64a6fb5755d57fe845832daf9853/src/stree.c#L5800-L5965) and [joint scaling updates](https://github.com/bpp/bpp/blob/4c48d9d96e9b64a6fb5755d57fe845832daf9853/src/prop_mixing.c#L466-L540).
4. **Then improve sampling efficiency.** Once the basic version is correct, explore ways to propose more values inside the allowed range without changing the distribution being sampled.

### Main difficulties and validation

- **Event times are connected.** Some nodes share the same event time, and ancestral events must precede their descendants. A bound on one age can therefore affect other ages too.
- **The probability calculations must remain correct.** Excluding ages changes the prior's total probability, which must be rescaled to one. With a fixed network, fixed bounds and fixed prior settings, this overall rescaling cancels from MCMC acceptance ratios. Keeping the existing proposals and rejecting out-of-bounds updates would therefore be the starting implementation.
- **Dates depend on the clock rate.** The first version would use a fixed rate to convert years into BPP's time units. A different assumed rate would change the numerical bounds.
- **Tight bounds can slow sampling.** Many proposed updates may be rejected. More efficient proposals would need checks that they still sample the intended constrained distribution.

I would begin with one constrained age on a small, artificial network. Tests would check that sampled ages follow the intended prior when sequence data are turned off, that no accepted update crosses a bound, and that disabling the feature restores the original behavior. I would then test shared ages, conflicting limits and checkpoint restarts.

The goal is a clear, reproducible way to enforce explicit age limits. Where independent evidence supports such limits, I would also compare alternative bounds to understand how much they affect the estimates.

## Scope and attribution

The scripts were developed and refined during my research, with AI-assisted coding and review. 

The C extension builds on [BPP](https://github.com/bpp/bpp), developed by Tomas Flouri, Bruce Rannala, Ziheng Yang and contributors; its licensing information is in [c/README.md](c/README.md). 
