# MAIS-O59(i), §4.2 in Lean 4

This package formalizes the no-pure-separator lemma from the
[pinned write-up](https://github.com/NicolaBernini/MAIS/blob/9057d5f592db89b4b8ecdb0d9b8bc0d2c1721e5d/contrib/O59/O59_part_i_writeup.md#42-pure-readouts-cannot-separate-proved).

- `MAIS.O59.no_pure_separator`: for arbitrary width-two quadratic input vectors,
  if each centred readout belongs to a single nontrivial real Fourier class,
  some incorrect label ties or beats the correct one.
- `MAIS.O59.wrongLabels_card`: there are exactly 100 correct-versus-wrong
  comparisons. `MAIS.O59.minMargin_nonpos` proves that their minimum is
  nonpositive under those same purity assumptions.

The proof handles both equal and different classes, including zero readouts and
ties. Nonnegative coefficients are enough for the reduction to readout scores;
the squared activations supply them. For different classes, if every label
could win, the two readouts would rank every pair oppositely. The resulting
strictly negative centred cross-product sum contradicts orthogonality (use
cyclic adjacency and its two distinct eigenvalues). For the same class, select
a pentagon vertex with an outward normal that has nonpositive dot product
with both readout directions. The normal cone at that vertex forces a positive
dot product with any nonzero direction that also wins there. This rules out
a winning nonnegative combination. Frequency two relabels the pentagon.

## Sharpness: one pure readout does not suffice

`MAIS.O59.Sharpness.exists_single_pure_separator` gives a width-two witness
with its first centred readout exactly pure, its second not pure, and
minimum margin at least **0.0136**. It is a rational perturbation of the
example in the [submission README](https://github.com/NicolaBernini/MAIS/blob/9057d5f592db89b4b8ecdb0d9b8bc0d2c1721e5d/contrib/O59/README.md#key-verified-numbers),
not a formal verification of that example's logarithmic formula.

The actual first readout is an exact combination of sine and cosine.
A separate rational approximation is used only for the margin calculation.
Lean derives the pentagon's trigonometric bounds, checks all 100 comparisons
by integer arithmetic, and subtracts a rigorous allowance for the difference
between the rational approximation and the exact first readout. The strict
positive margin and the §4.2 theorem then imply non-purity of the second
readout.

Using the pinned Lean and Mathlib versions, run from this directory:

```sh
lake exe cache get $(awk '/^import Mathlib\./ {print $NF}' NoPureSeparator.lean)
lake build
lake env lean -DwarningAsError=true NoPureSeparator.lean
lake env lean -DwarningAsError=true SinglePureCounterexample.lean
```

The axiom audit prints only standard Lean axioms (no `sorryAx`). This package
does not formalize the generalization
to other primes, any gradient-flow result, or the interval certificate.
