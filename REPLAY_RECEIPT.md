# Release replay

One replay of the frozen candidate bytes (before the DOI was added), from a fresh extraction, 14 December 2026, on macOS
(Apple silicon) with one thread. Interpreter and packages: CPython 3.12.11 (no -O), macOS 27.2.1 arm64, numpy 2.3.5 scipy 1.17.0 mpmath 1.3.0 python-flint 0.9.0 matplotlib 3.10.8 flint threads 1. Only release metadata changed afterwards: the
version and DOI line of `manuscript.tex` and `manuscript.pdf`, one paragraph of `README.md`, the release section of
`AI_INDEX.md`, `SHA256SUMS`, and the new files `CITATION.cff`, `.zenodo.json`, `ENVIRONMENT.txt`, `RESEARCH_GATES.json`,
`REPLAY_RECEIPT.md` and `.github/workflows/verify.yml`.

## Commands

Each script was run from `data/` exactly as in `README.md`, with its output written to a separate file and compared
with the stored output.

| Script | Exit | Output | Seconds |
|---|---|---|---|
| `code/cert_counterexample.py` | 0 | identical to `data/cert_counterexample.txt` | 0 |
| `code/lf_certificate.py` | 0 | identical to `data/lf_certificate.txt` | 4 |
| `code/nongeom_inequalities.py` | 0 | identical to `data/nongeom_inequalities.txt` | 0 |
| `code/general_check.py` | 0 | identical to `data/general_check.txt` | 82 |
| `code/qary_tables.py` | 0 | identical to `data/qary_tables.txt` | 342 |
| `code/figure.py` | 0 | identical to `data/figure.txt` | 48 |
| `code/shape_checks.py` | 0 | identical to `data/shape_checks.txt` | 565 |

`SHA256SUMS` verified before the run. The regenerated tables (`tab_bpcr.tex`, `tab_lf.tex`, `tab_dna.tex`) and
`figure_capacity.png` were byte-identical to the shipped copies; the regenerated `figure_capacity.pdf` differs only
because matplotlib records a creation time in it. Seconds are wall-clock on a shared laptop and are not part of
any compared output.

## Refusal under python -O

All seven scripts exit with "refusing to run with python -O" when assertions are disabled.

## Negative controls

- `nongeom_inequalities.py` with inequality (iii) tightened from 0.525 to 0.524 (the true value is 0.52473): fails
  with `AssertionError: (iii) ...`.
- `general_check.py` with the terminal block removed from the predicted support (lattice inputs only): fails with an
  infinite certificate gap at L = 2, delta = 0.7, N = 4.

## Paper

`manuscript.tex` was compiled with pdfLaTeX (three passes, `-halt-on-error`) on a separate copy; the text of the rebuilt
PDF equals the text of the shipped PDF (31 pages). After the DOI was added the PDF was rebuilt the same way; its text
differs from the approved PDF only by the version and DOI line.

## Linux CI

GitHub CI (ubuntu-24.04) reruns `cert_counterexample.py`, `nongeom_inequalities.py` and `general_check.py` with exact
output comparison, and `lf_certificate.py` with its certificate assertions and a declared tolerance on the printed
bounds (1e-9 bits; see `ENVIRONMENT.txt`), because that certificate's dual vector comes from a floating-point solver.
On Linux its certified lower bound for the minimum was 0.6129471953 bits against 0.6129471956 here; both are valid
certificates, and the paper reports the macOS values.
