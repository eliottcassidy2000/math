# The remaining Pascal deficit controls strong-signal separation

[Euler's half-chart refinement](https://github.com/eliottcassidy2000/math/blob/58b4c92abcf27924ece19993e64b700a8856910c/research/euler-gilbreath-growing-omissions-half-chart-refinement.md) improves the [uniform Gaussian overlap threshold](https://github.com/eliottcassidy2000/math/blob/bff447a87481a6ff1ffce147e59ecc9f10cff51b/research/gilbreath-strong-signal-growing-omissions-overlap.md) just above the dyadic seam. The same half-log threshold holds for every bank a fixed proportion below its next dyadic chart; the general bound interpolates according to the number of missing flip-code basis words.

Let Q be the next dyadic chart size above or equal to j and consider Q/2<j<Q, with deficit R=Q−j. Let D be the largest power of two at most R, x=λ/(4Q), and z=e^(−x). For S the exact sum of weighted single-component overlaps and T the actual Gaussian testing TV,
```
0 ≤ 1−(1−T)/S
  ≤ O( [exp(Q² z²/(2D))−1] / sqrt(x) ).
```
In particular
```
x ≥ log Q − (1/2) log R − O(1)
```
suffices for relative error o(1) as Q→∞. For R comparable to Q this is half log Q, throughout the chart rather than only near its beginning. For R of order Q^α, it is (1−α/2) log Q. At j=Q the even-register constraint vanishes; use the original full-cube threshold. The displayed bound is sufficient, not a claim of necessity for true overlap.

## Named parity lanes bound the whole census

The length-Q Pascal flip code C(Q,j) is identified, as a polynomial evaluation mask, with polynomials of degree less than Q divisible by (1+x)^R. Over F₂, it therefore consists of words divisible by (1+x)^D=1+x^D. Reduction modulo x^D−1 groups positions by their residue modulo D and shows that **each named lane has even parity**. Keep these D independent constraints and relax the remaining ones. For S_lane=Q/D, the relaxed weight enumerator is
```
[( (1+z)^S_lane + (1−z)^S_lane ) / 2]^D.
```
This is at most cosh(S_lane z)^D≤exp(D S_lane² z²/2), using (1±z)^S_lane≤exp(±S_lane z) for 0≤z≤1 and log cosh u≤u²/2. The strong-signal Gaussian tail comparison bounds the relative excess by a constant times (W(z)−1)/sqrt(x). Since D≤R<2D, the sufficient logarithmic condition follows.

The even-lane relaxation preserves the leading pair-count scale. In the actual code the weight-two words are precisely x^u+x^v with u,v congruent modulo D_+=the smallest power of two at least R: the valuation at x=1 of that polynomial is 2^v₂(v−u). There are exactly D_+ binom(Q/D_+,2) such words. Consequently the weight-two part of the **pairwise error bound** is on the scale Q² e^(−2x)/(R sqrt(x)) when x→∞. This diagnoses the bound's first active masks but does not make their sum a lower bound on the true overlap error.

The [divisibility-board factorization](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md) motivates retaining named local lanes; [the lowest dual mask count](https://github.com/eliottcassidy2000/math/blob/6676796e5840423d3d4102dfba85a987614a77e4/research/gilbreath-nondyadic-testing-correction-constant.md) supplies the exact valuation test; [the endpoint-marked degree filtration](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) distinguishes a forced part from additional integral constraints. This is a comparison of Gaussian model shifts, not an actual-prime estimate.
