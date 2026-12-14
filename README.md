# Sticky channels with a run-length cap: exact capacity, a corrected finite-cap formula and the worst noise at a given mean

Anonymous, 14 December 2026. AI-assisted, internally checked, not peer reviewed. No result
is formalised in a proof assistant.

Version 0.1.0-candidate. DOI [10.5281/zenodo.25213196](https://doi.org/10.5281/zenodo.25213196) (all versions: [10.5281/zenodo.25213195](https://doi.org/10.5281/zenodo.25213195)). GitHub CI on Linux compares the output of `code/lf_certificate.py` with a declared tolerance (see `ENVIRONMENT.txt`); all other compared outputs must match exactly. Repository https://github.com/ipitchford/sticky-channel-run-cap. Page https://evidencepress.org/releases/sticky-channel-run-cap/

## What this is about

In an additive-noise sticky channel every run of identical symbols is received with a
random number of extra copies, while the order and identity of the run symbols are
preserved. Bouette, Pearson, Con and Ribeiro (arXiv:2608.01433) proposed the channel as
a model for homopolymer length errors in DNA data storage and asked for its capacity,
with and without a cap N on the longest run the writer may use. Capacity here means
reliably decodable information per *written* symbol. The unrestricted formula for
Bernoulli extensions (their Conjecture 3.6) was proved by Metya and Mukherjee
(arXiv:2609.38243); this paper credits it to them and makes no priority claim.

## Main results (see `manuscript.pdf`)

- **Every cap, truncated geometric noise (Theorem 4.1, Corollary 4.2).** Capacity and
  the unique optimal run-length law for every cap N. For Bernoulli extensions with
  p < 1/2 and an even cap, the optimal code uses odd lengths followed by one block of
  consecutive lengths at the top.
- **A correction (Proposition 4.4, Table 3).** The closed form in Theorem 4.4 of
  Bouette et al. omits the last output equation; it is a valid upper bound but strictly
  exceeds the capacity except at one boundary point. Example, certified in ball
  arithmetic: p = 1/4, N = 2 gives 0.4004242372 bits per symbol against 0.4711576451.
- **Cost of a cap (Propositions 5.1–5.3).** The loss is at most −log(1 − e^(−CN)) nats
  for any bounded noise, and of exact order e^(−CN) for Bernoulli extensions.
- **Shape of the binary curve (Theorems 6.1–6.3).** Strictly decreasing up to φ^(−2),
  flat at log2 φ on [φ^(−2), 1/2], strictly increasing after; curvature 8(log φ)²/√5
  nats (1.1952317 bits) at the end of the plateau; an expansion near p = 1.
- **The worst noise of a given mean (Theorems 7.1–7.5, Table 4).** Exact quadratic law
  near uniform noise; the truncated geometric law is never worst for three or more
  possible additions; asymptotics near the largest mean; certified intervals otherwise.
- **Four-letter alphabets (Section 8, Table 5).** Capping runs at N = 3 costs between
  0.6 and 0.9 per cent of capacity over the range tabulated.

Everything concerns the mathematical model. No claim is made that any storage or
sequencing system follows it; real devices also delete and merge runs and have
length-dependent errors.

## Package contents

- `manuscript.tex`, `manuscript.pdf`: the paper (self-contained source; generated
  tables are inlined).
- `code/`: the scripts (MIT licence). `ba_solver.py` is an independent
  Blahut–Arimoto solver with two-sided bounds; the other scripts are listed in
  Appendix C of the paper and in `AI_INDEX.md`.
- `data/`: the recorded output of each script (`*.txt`), the generated LaTeX tables
  (`tab_*.tex`) and the figure.
- `REVIEW.md`: how the paper was checked and how disagreements were resolved.
- `SHA256SUMS`: hashes of every file.

## Replay

Requires `uv`. From the `data/` folder, with one thread:

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
RUN="uv run --no-project --python 3.12 --with numpy==2.3.5 --with scipy==1.17.0 --with mpmath==1.3.0 --with python-flint==0.9.0 --with matplotlib==3.10.8 python3 -I"
$RUN ../code/cert_counterexample.py   > cert_counterexample.txt    # Table 3
$RUN ../code/lf_certificate.py        > lf_certificate.txt         # Table 4
$RUN ../code/nongeom_inequalities.py  > nongeom_inequalities.txt   # Theorem 7.3 decimals
$RUN ../code/general_check.py         > general_check.txt          # Theorem 4.1
$RUN ../code/qary_tables.py           > qary_tables.txt            # Corollary 4.2, Table 5
$RUN ../code/figure.py                > figure.txt                 # Figure 1
$RUN ../code/shape_checks.py          > shape_checks.txt           # Sections 3, 5, 6
```

Do not use `python -O`: the scripts whose assertions carry a claim refuse to run under
it. Measured wall-clock times on a shared laptop: cert_counterexample 1 s; lf_certificate 3 s; nongeom_inequalities under 1 s; general_check 77 s; qary_tables 311 s; figure 48 s; shape_checks 500 s (about 16 minutes in total, plus first-time package download).

## Licences

Text, figure and data: CC0 1.0 (`LICENSE`). Code: MIT (`LICENSE-MIT`).
