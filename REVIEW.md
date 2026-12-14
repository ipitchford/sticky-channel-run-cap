# Review record

This file records how the paper was checked and how disagreements were resolved. It is
written for readers who want to know what was examined, not as a verdict on the paper.
The paper is AI-assisted, internally checked and not peer reviewed; no result is
formalised in a proof assistant.

## Origin

Three independent drafts addressed the same question: Conjecture 3.6 of Bouette, Pearson,
Con and Ribeiro (arXiv:2608.01433) on the capacity of additive-noise sticky channels, and
the capped version of the problem. They were merged into one paper. Where the drafts
disagreed, the disagreement was settled by proof and by exact or interval computation,
as listed below.

## Main points raised and how they were resolved

1. **Priority of the unrestricted formula.** Two drafts presented a proof of Conjecture
   3.6 without citing Metya and Mukherjee (arXiv:2609.38243), who proved it (their
   Theorem 5.1, with the endpoint p = 1 in Remark 5.2). The paper now credits that result
   to them (Theorem 3.1(b),(c)), keeps a short proof only because the same pairing
   argument is reused for the capped problem, and makes no priority claim.

2. **Theorem 4.4 of Bouette et al.** All three drafts found that the closed form in
   equation (26) of that paper omits the last output equation. Internal readers,
   an independent code audit and our own computations agreed. The paper states this
   neutrally (Proposition 4.4): equation (26) is a valid upper bound, strictly larger
   than the capacity except when N is odd and the root sits at the junction with their
   Theorem 4.1. Table 3 gives ball-arithmetic enclosures at eight points that satisfy
   the hypothesis of their theorem. Their Theorem 4.1, Lemma 4.6 and the lower bound
   1.8·1.3^(−N) are unaffected; the latter is rederived from Proposition 5.1.

3. **Three descriptions of the finite-cap support.** The drafts gave (a) an explicit
   Bernoulli rule with blocks of odd singletons and a terminal block, (b) a recursive
   splitting rule, and (c) a two-group rule for general truncated geometric noise. These
   were reconciled into Theorem 4.1 (general) with Corollary 4.2 (explicit Bernoulli rule).
   Checks: the general support is certified numerically in 288 cases (script
   `general_check.py`), and the Bernoulli rule matches an independent solver in 627
   cases for alphabet sizes 2, 3 and 4 (`qary_tables.py`).

4. **Cost of a cap.** The drafts gave three different bounds. The paper keeps the
   general upper bound −log(1 − e^(−CN)) (Proposition 5.1), the two-sided Bernoulli
   bound with explicit but loose constants 1/160 and 2.62 (Proposition 5.2), and the
   leading term for increasing noise (Proposition 5.3). The text says plainly that the
   observed normalised loss lies in [0.2768, 1.3863], far inside the proved constants.

5. **Units.** One draft used bits throughout, two used nats. The paper uses natural
   logarithms in all statements and reports numbers in bits, with each table and figure
   stating its unit; "capacity per input symbol" is defined in the introduction.

6. **Certificate lemma.** A reader noted that the equality clause of the certificate
   lemma needs the input to be supported on the allowed lengths. This is now stated
   (Lemma 2.1).

7. **First step of Theorem 7.3.** The step "the gradient must be affine" was replaced by
   a stated envelope lemma (Lemma B.3) with explicit hypotheses, each proved for every
   positive noise law (Lemma B.1). The decimal inequalities in the proof are checked in
   ball arithmetic (`nongeom_inequalities.py`); one step needs z < 1/3 near T = 1,
   which holds because z ≤ e^(−1.14) there; this is written out.

8. **Statement of Theorem 7.5.** The capped lower bound needs the trial input to be
   supported on {0, …, N−1}; this hypothesis was added.

9. **Notation.** Symbols reused for different objects across the drafts were renamed
   (for example the mean offset in Corollary 7.2 and the exponents in Theorem 7.4); a
   notation table is given.

10. **A decimal slip.** The curvature coefficient 8(log φ)²/√5 was first written as
    0.8284722 nats; the correct value is 0.8284715 nats (1.1952317 bits), confirmed
    independently in two computations.

11. **Practical framing.** Readers asked for the units a storage engineer uses, a
    four-letter example, and a clear statement of what the model leaves out (length-
    dependent errors, deletions, merged runs). Section 8 and Table 5 give four-letter
    capacities under caps; Section 9 states the limitations and that no claim is made
    that any storage or sequencing system follows the model.

## Material left out

One draft also contained finite-blocklength results (dispersion, third-order terms and
related coding theorems) for the same channel. They are a separate piece of work that
needs its own review and are not part of this paper.

## Checks run

- Ball-arithmetic certificates (python-flint/Arb): Table 3, Table 4, and the decimal
  inequalities of Theorem 7.3.
- An independent Blahut–Arimoto solver with two-sided bounds, used to test every
  closed-form rule and the figure.
- Numerical tests of Theorems 3.1 and 6.1–6.3 and Propositions 5.1–5.3 in multiple
  precision (`shape_checks.py`).
- Line-by-line reading of every proof by internal readers, and an independent audit of
  the finite-cap, worst-noise and shape arguments, which found no counterexample.
