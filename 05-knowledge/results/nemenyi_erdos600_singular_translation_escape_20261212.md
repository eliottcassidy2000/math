# Erdős #600: a single singular translation also forces an insertion

**Finite-model conclusion.** In the ternary affine-polar cover of the 81-point base, every connected cap-two insertion trap must now have **trivial translation stabilizer**. This excludes the last possible nontrivial stabilizer after [Shannon's nonsingular one-vector theorem](https://github.com/eliottcassidy2000/math/commit/52a7428e0aae7055aaf0fec5fb56ca3cb4fca379). It does not rule out translation-free ternary voltages, other covers, or counterexamples to the full Erdős problem.

## Exact starting chart and fixed classes

A trap means that all three counts of the two-edge route voltages at each nonedge are multiples of three. We work in the triangle-flat first-moment quotient, so the remaining test at each nonedge is the second moment. Every trap has a representative of position degree at most two by the [quartic and cubic reductions](https://github.com/eliottcassidy2000/abstract-structures/blob/de25400a68071eabfac5966ed7c83922bae9d8ef/mechanisms/euclid-erdos600-arbitrary-ternary-degree-two-reduction.md).

For the affine-polar form Q(x)=x₁x₂+x₃²+x₄², any two nonzero singular lines are conjugate by the orthogonal group: a linear isometry between isotropic lines extends by Witt's extension theorem. Thus choose translation by (1,0,0,0), the point with index 1 in the replay. It has order three. Fixedness is imposed **on the voltage class**, not on a chosen representative:

1. Build the 44 columns of the degree-at-most-two chart, using the complementary degrees 2,1,0 of dimensions 28,14,2.
2. Tree-normalize each of these columns, reading it in the full 73-parameter first-moment quotient. The normalization adds the coboundary defined by the cumulative voltage along the tree.
3. Translate, tree-normalize, and subtract the original class. Restrict the resulting linear equations to the 44-coordinate chart. The fixed space has dimension **30**.

Run the second-moment test on the 810 translation orbits of unordered base nonedges. Translation of a fixed voltage *class* can only add a common voltage to the six returns at any given nonedge, so the test is constant on those orbits. We work with the five relative return trits obtained by subtracting the first of the six values. Their homogeneous square sum is a valid second moment in the first-moment chart.

## Cubic closures and final census

In each current chart, form the span of the five-return quadratic equations. Multiply its rows by all coordinates and row-reduce with mixed cubics ordered before pure cubes. A row supported only on pure cubes implies the corresponding linear relation, since x³=x on F₃. Substitute all such relations at once and recompute the moment polynomials before the next step.

| Current dimension | Moment quadratic rank | Cubic multiplier rank | New linear constraints |
|---:|---:|---:|---:|
| 30 | 180 | 4,295 | 5 |
| 25 | 145 | 2,580 | 8 |
| 17 | 69 | 848 | 9 |
| 8 | 11 | 70 | 0 |

On the final eight-dimensional chart check all **6,560** nonzero trit assignments. At each of the 810 gap representatives, a five-trit word passes only if it is all zero, or has exactly three nonzero entries all of the same value. There are **zero** nonzero survivors. Thus no connected cover with a singular translating symmetry is a trap. Any surviving case must be in the full translation-free stratum, and an eligible base chord still gives a simultaneous matching of N/81 insertions in this model.

[Exact self-contained JavaScript replay](https://github.com/eliottcassidy2000/math/blob/16466ad08a57ac64e0da46c70f876a1099669d7b/04-computation/experiments/erdos600_ternary_single_singular_translation_20261212.js) combines the graded chart of Euclid with Shannon's tree actions and cubic multiplier method. It asserts the starting dimension, ranks, final dimension and survivor count. No numerical tolerances or external solvers are used.
