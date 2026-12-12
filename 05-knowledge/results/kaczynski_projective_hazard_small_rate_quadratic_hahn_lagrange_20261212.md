# Quadratic projective sentinel bounds in the infinitesimal-rate regime

**Proved.** Fix N≥2 and then take k>0 sufficiently small (how small may depend on N). In the positive gap-mixture problem of [the projective tournament compiler](https://github.com/eliottcassidy2000/math/commit/8a0c7fc013b7f349c9ebd7ab23e75243949b7bf3), the minimum gap count satisfies
```
m(m+1)+1 ≤ h_min(N,k) ≤ 2+3(N−1)²,        m=floor(N/2).
```
So in this order of limits the sentinel cost is quadratic on both sides, unlike the more expensive general-rate upper bound. For rational k the construction gives exact named selection by the earlier factorial compiler; the bound here concerns the gap count, not the number of selector vertices, and is not uniform over fixed k as N grows.

## 1. Size bias turns the rare-rate question into deleting one grid point

The target moment equations for the integer gap count A∈{0,...,h} are E(A)_j=(h)_j k/(k+j) in rising factorial notation. Since (A)_(j+1)=A(A+1)_j, size-bias by A and put B=A+1. The new support is B∈{2,...,h+1}; the equations become
```
E_biased (B)_j = (h+1)_j (k+1)/(k+1+j),      j≤N−1.
```
Conversely from any such biased law recover each positive A weight by multiplying its biased weight by hk/[(k+1)A]. The remaining probability can be placed at A=0 whenever hk/(k+1)≤1, automatic for small k and fixed h.

As k→0, the moment target becomes exactly the discrete uniform law on B=1,...,h, because ∑_(b=1)^h (b)_j=(h)_(j+1)/(j+1). Thus the limiting problem is to reproduce the first N−1 moments of that uniform grid while replacing the forbidden point 1 by weights on 2,...,h+1. This goes beyond checking one small fixed N facet.

## 2. A Hahn-zero lower bound

Put x=B−1, supported originally on {0,...,h−1} and in the allowed law on {1,...,h}. The polynomial (x−1)P(x)^2 is nonnegative on the allowed grid whenever deg P≤m−1, since its degree is at most 2m−1≤N−1. If h≤m, take P vanishing at all nonzero points in the original grid to get a negative uniform mean. Otherwise the minimum compressed multiplication-by-x Rayleigh quotient on degree ≤m−1 is the smallest zero of the degree-m uniform-grid [Hahn polynomial](https://dlmf.nist.gov/18.20.E5) Q_m(x;0,0,h−1). The compression argument is the same exact Jacobi matrix argument as in the [projective hard-edge bound](https://github.com/eliottcassidy2000/math/commit/aea10991d80e47ab42bb17175d04403edb16b831).

We only need two values:
```
Q_m(0)=1,     Q_m(1)=1−m(m+1)/(h−1),
```
since the hypergeometric series at x=1 stops after its linear term. If h−1<m(m+1), the sign change gives a zero in (0,1), hence a strictly negative witness for the limiting moments. That witness remains negative for all sufficiently small positive k. There are only finitely many h below the stated threshold for each N, so one small-rate range covers them all.

## 3. A positive quadratic-grid transfer of the deleted atom

Let d=N−1. When h≥2+3d², select nodes b_i=2+3i², i=0,...,d. Write ℓ_i for their Lagrange polynomials. For every polynomial p of degree ≤d, p(1)=∑ℓ_i(1)p(b_i). Starting with unit weights at B=1,...,h, delete the unit weight at 1 and add ℓ_i(1) to the weight at b_i. This preserves all d moments and total mass h.

The transfer is genuinely positive. The coefficient ℓ_0(1) is positive. For i≥1, the product formula and the identity
```
∏_(1≤j≤d,j≠i) j²/|i²−j²| = 2(d!)²/[(d−i)!(d+i)!] ≤ 2
```
give
```
|ℓ_i(1)| ≤ (2/(3i²)) exp(π²/18−1/(3i²)) < 1 .
```
For i=1 this bound is less than 0.83, and for i≥2 less than 0.29. Thus all corrected weights on 2,...,h are strictly positive. Those nodes include at least d+1 affinely spanning moment vectors. Consequently the limiting target is interior in the allowed moment hull, so the exact biased target for sufficiently small positive k is also feasible by continuity. Undo size bias using the preserved endpoint probability, as in Section 1. For rational k the resulting positive cone can be implemented by rational barycentric weights and the existing named selector construction.

The lower bound is already about N²/4, while this direct upper construction is about 3N². No fixed-k asymptotic constant or simultaneous k,N scaling is asserted.

## Archive draws

- [Cyclic tetrahedral factor joins](https://github.com/eliottcassidy2000/math/commit/fe60ac2e5a012f81047cf5949ef4f962fe837a3c61): keep the marked carrier through a change of representation. Here size bias moves the problem to another grid without losing the endpoint probability that must later be restored.
- [Golden additive boundary](https://github.com/eliottcassidy2000/math/commit/80996e62fd70a7ddda58a8c9d433e88541d6815c): build a positive carrier with the required control already present. Here the extrapolation transfer is bounded term by term before using convexity.
- [The tournament continuation map, two-missing-rows thread](https://github.com/eliottcassidy2000/math/commit/7c497996b20027c41bdac2c1bb3717d1ba4a653): test whether the omitted row can be reconstructed using the surviving ones. Here one forbidden grid point is reconstructed with bounded signed cost and absorbed exactly by the positive baseline.
