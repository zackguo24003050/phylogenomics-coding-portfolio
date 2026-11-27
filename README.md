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

I would like to extend the initializer work into **node-specific time constraints and literature-informed priors**, starting with a fixed demographic network. The following is a proposed design, not an implemented feature. It contains no study-specific dates or parameter settings.

### Existing time prior

BPP's `tauprior` specifies a gamma or inverse-gamma distribution for the root age. For the inverse-gamma option,

$$
p(\tau_R)=\frac{\beta^\alpha}{\Gamma(\alpha)}
\tau_R^{-(\alpha+1)}\exp(-\beta/\tau_R),\qquad \tau_R>0,
$$

with mean $\beta/(\alpha-1)$ when $\alpha>1$. Other node ages follow a joint time prior subject to the tree or network ordering; they do not each receive an independent copy of this root prior. See the [BPP manual](https://bpp.github.io/bpp-manual/bpp-4-manual/#21-tauprior).

For the undated, fixed-network setting in the supported source version, the time-dependent part can be written as

$$
p_0(\boldsymbol\tau\mid S)\propto
p(\tau_R)\tau_R^{-(d-1)}
\mathbf{1}\{\boldsymbol\tau\in\mathcal A(S)\},
$$

where $d$ counts independently proposed ages, including the root, and $\mathcal A(S)$ is the region allowed by the network. Nodes sharing one event time represent one age parameter. The root-prior update in [`propose_tau`](https://github.com/bpp/bpp/blob/4c48d9d96e9b64a6fb5755d57fe845832daf9853/src/stree.c#L5800-L5965) includes this $\tau_R^{-(d-1)}$ factor. This formulation is scoped to that setting, rather than every BPP analysis mode.

### Example: an introgression event cannot be too recent

Suppose independent evidence indicates that an event occurred **at least $T_{\min}$ years ago**. Ages increase backwards from the present, so this imposes a lower bound, not an upper bound. Under a strict clock with a fixed rate $\mu_y$ per site per year,

$$
\tau_k=\mu_y T_k,\qquad L_k=\mu_y T_{\min},\qquad \tau_k\ge L_k.
$$

If the rate is per generation, the conversion is instead $\tau_k=\mu_g T_k/g$, where $g$ is years per generation. These are symbolic examples, not assumptions used in the unpublished study. BPP's time units and conversion are described under [model parameters](https://bpp.github.io/bpp-manual/bpp-4-manual/#model-parameters).

One clear target is the existing **joint prior conditioned on the allowed interval**:

$$
p_C(\boldsymbol\tau\mid S)=
\frac{p_0(\boldsymbol\tau\mid S)
\mathbf{1}\{L_k\le\tau_k\le U_k\}}{Z_C},
$$

where $U_k=\infty$ for a lower bound alone and $Z_C$ is the probability of the constraint under the original joint prior. The network's age ordering still applies. With a fixed network, fixed bounds and fixed prior hyperparameters, $Z_C$ is constant and cancels from Metropolis–Hastings ratios. A proposal outside the interval has zero acceptance probability; valid proposals retain the existing ratio when the proposal mechanism is unchanged.

### How I would implement it

1. **Read bounds by node label.** Map labels to independent age parameters, combine bounds on nodes that share an age, and reject specifications incompatible with the network ordering.
2. **Initialize inside the allowed region.** Generate valid starting ages while preserving parent–child ordering and shared-event equalities. The current initializer could help supply valid states, but initialization alone cannot enforce a prior constraint.
3. **Check every move that changes ages.** Begin by retaining the existing proposals and rejecting any candidate state that violates a bound. Cover both local tau moves and joint scaling moves. BPP's [`prop_mixing.c`](https://github.com/bpp/bpp/blob/4c48d9d96e9b64a6fb5755d57fe845832daf9853/src/prop_mixing.c#L466-L540) also changes ages, so editing only `propose_tau` would be insufficient. Rejected moves must restore all affected state.
4. **Improve efficiency after checking correctness.** Bound-aware proposals may reduce rejection, but their proposal ratios must remain correct. BPP's local time moves also rescale gene-tree ages, so demographic boundaries, proposal limits and transformation Jacobians need separate treatment.

### Literature-informed distributions

A published age estimate usually carries uncertainty. Instead of a hard cutoff, a positive calibration factor $w(\tau_k)$ could favor a plausible range while retaining probability outside it:

$$
p_{\mathrm{cal}}(\boldsymbol\tau\mid S)
\propto p_0(\boldsymbol\tau\mid S)w(\tau_k).
$$

For example, a lognormal factor could represent an uncertain event age. Each affected move would add $\log w(\tau_k')-\log w(\tau_k)$ to its log acceptance ratio. Multiplying by this factor does **not** generally make the marginal prior on that node exactly lognormal, because the joint time prior and ordering also shape it. External evidence should be chosen independently of the sequence data being analysed to avoid counting the same evidence twice.

### Main difficulties and validation

- **Coupled ages:** a constraint on one event can change the prior distributions of other ages, including the root. Network mirror nodes and shared ages must remain consistent.
- **Normalization:** conditioning the whole joint prior is different from truncating and renormalizing each node's conditional prior while preserving the original root marginal. The latter can introduce state-dependent normalizing terms. Even the global $Z_C$ needs reconsideration when comparing models or estimating prior hyperparameters.
- **Clock uncertainty:** a fixed threshold in years becomes a rate-dependent threshold in substitution units if the clock rate is estimated. Supporting that would extend the first implementation.
- **Sampling near boundaries:** repeated rejection can slow mixing. A constrained posterior is a changed model, so faster convergence or improved biological accuracy is not guaranteed.

I would first test a single bounded age on a small synthetic network: compare prior-only simulations with a calculable truncated prior, verify that every move respects the bounds, and check that disabling the feature reproduces stock behavior. Broader support would follow only after tests for shared ages, infeasible constraints and checkpoint restarts. The initial goal is a transparent way to incorporate external evidence and measure sensitivity to it.

## Scope and attribution

The scripts were developed and refined during my research, with AI-assisted coding and review. I am responsible for checking their behavior and the material shared here.

The C extension builds on [BPP](https://github.com/bpp/bpp), developed by Tomas Flouri, Bruce Rannala, Ziheng Yang and contributors; its licensing information is in [c/README.md](c/README.md). The abstract retains its manuscript authorship and is not covered by the code license.
