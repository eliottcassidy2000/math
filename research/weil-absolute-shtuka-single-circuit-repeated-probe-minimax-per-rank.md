# Repeated circuit probes: exact minimax error per coefficient rank

For the [ordinary m-line circuit](https://github.com/eliottcassidy2000/math/blob/407b659dd2db61f754d92a2c3eae626d9ee60557/research/weil-absolute-shtuka-single-circuit-optimal-tied-law.md), now allow arbitrary repeated columns tied to each named flag. Normalize the absolute discrepancy by the coefficient matrix rank r>0, as in the [split-cover budget](https://github.com/eliottcassidy2000/math/blob/10734c4e94b2fc82af978bec4b9d6a306a1804dd/research/absolute-shtuka-near-distributive-circuit-rank-budget.md). The exact minimax error per rank is
```
e = (m−2)/((m−1)(m+2)).
```
Choose a uniform singleton with probability m e and otherwise a uniform pair. For the triangle this gives **1/10 per coefficient rank**, as opposed to the separate 1/8 *raw*, one-use minimax. This works for arbitrary tied repetitions in the ordinary field model. It is not a bound on the arithmetic source.

## Translate ties into subspaces

Let U_i be the span of coefficient columns carrying label i in the r-dimensional total coefficient span. Set D=Σ dim U_i, T=Σ_{i<j} dim(U_i∩U_j), and c=dim(∩_i U_i). Since the circuit has one linear relation with no zero coefficient, the kernel of the sum of U_i⊗L_i is precisely the common intersection (put the same vector in each slot scaled by its circuit relation coefficient). The actual target is (D−c)/(m−1). The singleton–pair law with singleton mass p gives discrepancy
```
a D − b T + c/(m−1), 
a = (2−p)/m − 1/(m−1),   b = (1−p)/binom(m,2).
```

## Lower bound against every law

Symmetry lets us assume the law exchangeable; denote its empty and singleton masses by p_0 and p_1. Take m−1 copies of the same one-dimensional coefficient space and one absent label. The target is one, hence p_0+p_1/m≤delta at uniform per-rank error delta.

Next choose m pairwise transverse half-dimensional spaces U_i in a common coefficient space of dimension r. Every activated pair already spans the ambient coefficient space, so the expected rank divided by r is 1−p_0−p_1/2. The actual normalized target after dividing by r is m/(2(m−1)). Thus (m−2)/(m−1)−2p_0−p_1≤2delta. Together these two inequalities give (m−2)/(m−1)+(m−2)p_0≤(m+2)delta. The half-dimensional test is possible over an infinite field using distinct lines in dimension two. Over a finite field take graphs of distinct scalar multiplications in the square of a sufficiently large finite extension, regarded as vector spaces over the base field. Differences of distinct scalars are invertible, so the spaces are pairwise transverse. This uses repeated columns only to span each named U_i.

## Upper bound for all tied matrices

Use p=m e, so a=2e/m≥0 and b≥0. Split off the common intersection: the contribution of the shared c-dimensional space to the discrepancy is zero, since the active set is never empty and on that common space both readings give c. Pass to the quotient of dimension R=r−c and use D,T for its statistics, now with total intersection zero.

First, pairwise dimension inequalities imply T≥max(0,(m−1)D−binom(m,2)R). Hence aD−bT is at most a m R/2=eR: the upper piecewise-linear envelope increases up to D=mR/2, then has slope a−b(m−1)≤0.

Second, within each U_i, the subspaces U_i∩U_j for j≠i have zero total intersection. Subadditivity of codimensions gives Σ_{j≠i} dim(U_i∩U_j)≤(m−2)dim U_i. Thus T≤(m−2)D/2. Also D≤(m−1)R by the same codimension inequality for the whole family. Since a−b(m−2)/2=−e/(m−1), the discrepancy is at least −eR. Dividing by r completes the sharp bound. Both extremizers are the two probes used above.

[Exact/partial readout](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) distinguishes one column from a whole tied span. [Shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) requires one law for both extremal probes. [Separate structural parameters](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) keeps the coefficient rank separate from the number of marked labels and from the full-order intersection.
