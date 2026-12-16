# Exactly which residual class leaves can an ordered threshold bank realize?

The [remaining-lie-mass bound](https://github.com/eliottcassidy2000/math/blob/4bbe0657a36d7a73728cecc1c1ab6c48204763f4/research/collatz-threshold-class-leaf-residual-lie-mass.md) is also sufficient. This gives a complete transcript-level inverse, not a new minimax depth for an entire decision tree.

Consider N≥2 boards with alternating classes, genuine nonconstant threshold comparisons, and e lies. Prescribe a nonempty set of compatible boards x₁<⋯<x_k, all of one class, with remaining lie allowances r_i. Put T=Σ(r_i+1). A transcript has exactly those surviving boards and allowances **if and only if T≤e+1**, assuming up to 2e+1 physical copies per threshold. Its minimum length is the sum of the following two endpoint charges, one for each extreme board:

- e−r_i if that extreme is one of the surviving boards;
- e+1 if that extreme is excluded.

For example, if neither extreme survives, all such profiles can be realized in exactly 2e+2 reads, regardless of the gaps or the individual allowances. This does not mean one fixed bank achieves every profile simultaneously.

## Exact construction

Assign a mismatch profile d(x): set d(x_i)=e−r_i on the prescribed boards and set d=e+1 everywhere else. Across genuine thresholds, decompose the differences in d into upward and downward steps. One reply at a cut contributes a mismatch to every board on one side and none on the other. Thus each positive step can be implemented by right-side mismatches, and each negative step by left-side mismatches.

Let D be the total downward variation. Each gap between surviving boards contains an excluded board, by alternation. The descent into x_i costs r_i+1, except the descent into x₁ is absent when x₁ is the first board. It follows in both cases that
```
d(first board) − D = e+1−T.
```
If this number is nonnegative, add exactly that many pairs of opposite replies at any one genuine threshold. Each pair adds one mismatch to every board without altering the differences. The resulting mismatch counts are exactly d. The maximum unpadded multiplicity of any cut is at most T; padding adds at most 2(e+1−T), so no cut needs more than 2e+1 copies. This is a valid transcript under any of its surviving hypotheses, because the transcript's mismatch count is e−r_i there.

Conversely the cited mass proof gives T≤e+1. Every nonconstant threshold is honest at exactly one of the two extreme boards for each reported bit; it always mismatches the other. Thus every transcript, not just the construction, has length d(first)+d(last). If an endpoint survives its count is prescribed; if excluded it must have at least e+1 mismatches. The constructed profile attains both endpoint minima exactly.

## Small explicit inverse

With e=3 and nine boards indexed 0 through 8, keep the even boards 2 and 6 with remaining allowances 1 and 0. The target mismatch row is
```
4,4,2,4,4,4,3,4,4 .
```
Use two left mismatches at the cut before 2, two right mismatches before 3, one left mismatch before 6 and one right mismatch before 7. Add one pair of opposite replies before 1. This gives the target in exactly eight reads. The constraint is T=3≤4, not a condition on how far apart the retained boards are. The construction applies to the normalized threshold interface; physical cells must separately realize the demanded copies.
