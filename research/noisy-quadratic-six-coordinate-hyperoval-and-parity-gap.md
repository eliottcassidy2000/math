# The six-disagreement quadratic budget has a parity gap

For q=6 and degree D=2, with the exact invariant base and all disagreements retained, the first six minimum phase lengths are
```
required distance       1  2  3  4  5  6
minimum number of bits  3  4  5  6  8  9.
```
The fourth through sixth cases extend the [Reed–Solomon range](https://github.com/eliottcassidy2000/math/blob/f202234ede4e80041157e934646f19dfbe0b1d58/research/noisy-reflection-phase-reed-solomon-sharp-budget.md) and are in three field coordinates rather than the [two-coordinate spread](https://github.com/eliottcassidy2000/math/blob/b651bd5ea0f7183952696c4fa8e56cc338948714/research/noisy-reflection-phase-projective-spread-exact-all-distances.md). Distance five means at most two erroneous phase bits can be corrected.

Let Z_j be the set of nonzero disagreements d on which phase bit j fails to separate x=0 from x=d. The missed-pair polynomial I_j(d) has degree ≤2 and I_j(0)=1. The [Boolean support lemma](https://github.com/eliottcassidy2000/math/blob/4ba2ee06f89c5a1eb02a5dbd774357a8c6530e02/research/path-mirror-low-degree-quantitative-aliases.md) applied to I_iI_j gives at least three nonzero points in every Z_i∩Z_j (degree ≤4 and support at least four including zero). Each Z_j has **odd** size because I_j on six variables has even total Boolean support: sum over the cube kills each monomial of degree less than six.

If seven reads could give distance five, each nonzero disagreement would be in at most two Z_j. But the 21 pairs of indices each require at least three intersections. The 63 nonzero disagreements must therefore each belong to exactly two Z sets, and every pair of sets meet at exactly three points. Each Z_j consequently has 6·3=18 points, contradicting odd size. More generally eight reads cannot give distance six: the 28 pair intersections require at least 84 incidences, but the same two-miss budget allows only 63. Smaller counts for these targets are already excluded by the punctured-degree bound. At distance four that bound gives six directly.

For the upper constructions regard d as F₄³. Use tests given by nonzero linear functionals indexed by points in the projective plane on the dual of F₄³, followed by the quadratic finite-field phase of the original encoding. For every nonzero disagreement, the missed tests are exactly the chosen points on its projective line. Start with the explicit six-point hyperoval
```
{ [1:t:t²] : t∈F₄ } ∪ { [0:1:0], [0:0:1] }.
```
Every line meets it in zero or two: restricting a line to the parabola gives a quadratic, with the relevant point(s) at infinity providing the complementary roots when a coefficient is zero. More explicitly, when both linear and quadratic coefficients are nonzero the polynomial has zero or two roots (a root can be paired with its translate by the nonzero ratio of these coefficients), with neither point at infinity; when just one is nonzero it has exactly one root and one point at infinity; the line at infinity meets both. Thus the six reads give distance four. There are 21 lines total and 15 secants, so an external line exists. Add respectively two or three distinct points on a single external line. That line meets only the added points; every other line meets at most two of the hyperoval and at most one added point. The resulting eight- and nine-read systems give distances five and six. The parity bound rules out seven even for nonlinear quadratic phase tests, not merely for field-linear evaluation codes.
