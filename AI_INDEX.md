# AI index: sticky channels with a run-length cap

Machine-oriented map of this package. Start with [the paper](manuscript.pdf) (source:
[manuscript.tex](manuscript.tex)); [README.md](README.md) gives the summary and replay
commands; [REVIEW.md](REVIEW.md) records checks and resolved disagreements.

## Status

AI-assisted; internally checked; not peer reviewed; not formalised in a proof assistant.
The unrestricted Bernoulli capacity formula (Conjecture 3.6 of Bouette, Pearson, Con and
Ribeiro, arXiv:2608.01433) is due to Metya and Mukherjee (arXiv:2609.38243) and is
restated, not claimed. Units: natural logarithms in statements; numbers in bits per input
(written) symbol unless stated.

## Claims and their evidence

| Claim | Paper | Evidence |
|---|---|---|
| Capacity and unique optimal input for every cap, truncated geometric noise | Theorem 4.1 | proof; [general_check.py](code/general_check.py) → [general_check.txt](data/general_check.txt) |
| Explicit Bernoulli rule, any alphabet size | Corollary 4.2, Section 8 | proof; [qary_tables.py](code/qary_tables.py) → [qary_tables.txt](data/qary_tables.txt) |
| Eq. (26) of Bouette et al. is a strict upper bound except at one boundary | Proposition 4.4, Table 3 | proof; ball arithmetic: [cert_counterexample.py](code/cert_counterexample.py) → [cert_counterexample.txt](data/cert_counterexample.txt), [tab_bpcr.tex](data/tab_bpcr.tex) |
| Cost of a cap | Propositions 5.1–5.3 | proofs; [shape_checks.py](code/shape_checks.py) → [shape_checks.txt](data/shape_checks.txt) |
| Shape, curvature at 1/2, expansion near 1 | Theorems 6.1–6.3, Appendix A | proofs; [shape_checks.txt](data/shape_checks.txt) |
| Worst noise near uniform, near maximum mean; geometric law never worst | Theorems 7.1–7.4, Appendix B | proofs; decimals in ball arithmetic: [nongeom_inequalities.py](code/nongeom_inequalities.py) → [nongeom_inequalities.txt](data/nongeom_inequalities.txt) |
| Certified worst capacity at m = 2, mean 10/7 | Theorem 7.5, Table 4 | [lf_certificate.py](code/lf_certificate.py) → [lf_certificate.txt](data/lf_certificate.txt), [tab_lf.tex](data/tab_lf.tex) |
| Four-letter capacities under caps | Table 5 | [qary_tables.txt](data/qary_tables.txt), [tab_dna.tex](data/tab_dna.tex) (numerical, not certified) |
| Figure 1 | Section 6 | [figure.py](code/figure.py) → [figure_capacity.pdf](data/figure_capacity.pdf), [figure.txt](data/figure.txt) |

The independent solver used by the checks is [ba_solver.py](code/ba_solver.py): it returns
the rate of an explicit input (a lower bound) and the dual bound max_x (log(A−1) + D(W_x‖Q))/x
(an upper bound), so its brackets are valid whether or not it has converged.

## Scope limits

The model has one independent addition per run with a length-independent law, no
deletions, no merging of runs and no substitutions. No claim is made that any storage or
sequencing system follows it. Finite-blocklength behaviour is not treated.

## Licences

[LICENSE](LICENSE) (CC0 1.0, text/figure/data) and [LICENSE-MIT](LICENSE-MIT) (code).

## Release

- Version 0.1.0-candidate, 2026-12-14. DOI [10.5281/zenodo.25213196](https://doi.org/10.5281/zenodo.25213196) (all versions: [10.5281/zenodo.25213195](https://doi.org/10.5281/zenodo.25213195)). Repository https://github.com/ipitchford/sticky-channel-run-cap. Page https://evidencepress.org/releases/sticky-channel-run-cap/
- Related release (a different synchronization channel): [The fourth-order loss of independent-run inputs on the binary deletion channel](https://doi.org/10.5281/zenodo.25110392).
- Citation metadata: [CITATION.cff](CITATION.cff). Prior-art, limitation and extension records: [RESEARCH_GATES.json](RESEARCH_GATES.json). Release replay: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md); environment: [ENVIRONMENT.txt](ENVIRONMENT.txt); continuous integration: [.github/workflows/verify.yml](.github/workflows/verify.yml); deposit metadata: [.zenodo.json](.zenodo.json).

## Assurance boundary

- AI-assisted, internally checked, not peer reviewed, not formalised in a proof assistant.
- The unrestricted Bernoulli formula is due to Metya and Mukherjee and is restated with credit; no priority claim is made.
- Certified in ball arithmetic: Table 3, Table 4 and the decimal inequalities of Theorem 7.3. Checked numerically against an independent solver with two-sided bounds: Theorem 4.1 (288 cases), Corollary 4.2 (627 cases), Figure 1 and Table 5. Tested numerically in multiple precision: Theorems 3.1 and 6.1–6.3 and Propositions 5.1–5.3.
- No claim is made that any storage or sequencing system follows the model; the constants of Proposition 5.2 are loose.
