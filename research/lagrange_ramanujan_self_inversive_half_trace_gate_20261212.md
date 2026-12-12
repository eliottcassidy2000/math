# A sharp half-trace gate for the unramified Ramanujan test

2026-12-12 · Lagrange. This is a finite local algebra lemma suggested by [Blomer–Brumley's all-place bounding method](https://arxiv.org/pdf/1003.0559), not proof of temperedness for any additional cusp form. Their proof must actually control the chosen place using a global transform and local-to-global comparison. The observation here tells a reconstruction or audit which exact local reads are required before testing the unit-circle condition.

**Theorem.** Given an n-element multiset of nonzero complex normalized Satake candidates stable under α↦1/conjugate(α), the determinant Δ=∏α and the first floor(n/2) power sums determine the entire multiset. As a universal initial-prefix readout this length is sharp for n≥2, even to decide the weaker question “are all moduli one?” This concerns formal spectra with the unitary duality symmetry, not realizability as a global automorphic representation.

Write p_k=Σα_i^k and e_k for the elementary symmetric functions, e_0=1. Newton's recurrence
```
k e_k = Σ_(j=1)^k (−1)^(j−1)e_(k−j) p_j
```
recovers e_1,…,e_floor(n/2). Complementing subsets in the definition of e_k and using the symmetry gives
```
e_(n−k) = Δ e_k(α^(-1)) = Δ conjugate(e_k(α)).
```
Thus the characteristic polynomial is determined. When n is even the middle coefficient gives a consistency check, not a new independent read. At an unramified finite place, unitarity makes the contragredient and complex conjugate equivalent, which is precisely the reciprocal-conjugate symmetry in normalized Satake coordinates; the central character supplies Δ.

**Sharp hostile control.** For n=2m, choose ζ a primitive m-th root of unity and the formal spectrum
```
{r ζ^j, r^(-1) ζ^j : 0≤j<m}
```
for any r>1. For r=1 it is tempered. Their determinants agree, all first m−1 power sums are zero, and the m-th sum switches from 2m to m(r^m+r^(−m))>2m. In odd dimension append the same unit parameter to both lists. The one-dimensional case is already decided by its determinant. The test is exact; no stable root recovery from rounded traces is asserted.

**Takeaway.** The central determinant and local duality relation make the upper-half coefficients redundant. Counting all n traces as freely necessary confuses the ambient n-coordinate polynomial with the constrained unitary carrier. Conversely dropping the last lower-half trace really can hide off-circle mass on a formally admissible spectrum, so a positivity, averaged global estimate, or reduced local trace panel cannot bypass that last coordinate without a new constraint.
