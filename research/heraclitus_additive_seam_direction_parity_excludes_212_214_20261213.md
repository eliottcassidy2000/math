# Direction counts exclude 212 and 214 seam errors at 64 rows

This tightens the unrestricted [212–224 bracket](https://github.com/eliottcassidy2000/math/commit/e137c05886316e7a011b6af015be9d6e8946cdb9) to **216–224**. It uses the existing exclusion of 50 errors on 32 rows and the [optimal hyperplane cross-cost](https://github.com/eliottcassidy2000/math/commit/40aa5ebdb77cf9f15ee801f1aac0b143a3a5d718/research/additive_seam_rigid_hyperplane_cross_cost.md), not an additional assumption on the assignments.

An additive seam on V=F₂⁶ assigns row covectors h_x. The unordered edge xy is bad when (h_x+h_y)(x+y)=0. Its total bad count B is even, and if B<224 both halves for every nonzero covector a have at least 52 bad pairs. Let e_v count bad pairs in direction v≠0, e_0=0, and E_a count bad pairs crossing the two a-halves, so E_a=Σ_(a(v)=1) e_v.

Suppose B=212, and write Δ_a=108−E_a≥0 for a≠0 (the two halves consume at least 104). Each bad pair crosses exactly 32 of the 63 cuts, so ΣΔ_a=63·108−32·212=20. The Walsh transform of e at a≠0 is B−2E_a=−4+2Δ_a. For each v≠0, inversion gives
```
64 e_v = 216 + 2 Σ_(a≠0) Δ_a (−1)^a(v),
176 ≤ 64 e_v ≤ 256.
```
Hence e_v is 3 or 4. To sum to 212 among 63 directions there must be 40 directions with e_v=3 and 23 with e_v=4.

But the 32 unordered pairs of one direction form a perfect matching on the row set. XOR the bad bits over that matching. The 32 constants vanish; the remaining sum is (Σ_x h_x)(v). Thus the directions with odd e_v are exactly the nonzero directions where one linear covector takes value 1. Their number is 0 or 32, never 40. This contradiction eliminates 212, and parity eliminates 213.

## General form and next constraint

For B<224 let η_a=((B−104)−E_a)/2. These are nonnegative integers because both affine five-flats' bad counts and B are even. Their sum is (31B−6552)/2. Regard η as multiplicities of the nonzero cut covectors, and w_v as the number of these columns on which v evaluates to 1, counted with multiplicity. The same inversion yields for v≠0
```
e_v = B−208−w_v/8,   w_v ≡ 8(Σ_x h_x)(v) (mod 16).
```
At B=214 this multiset has length 41. If H=Σ_x h_x is zero, it is already 16-divisible. If H is nonzero, append **eight copies of the nonzero column H**: the length is now 49 and every weight is divisible by 16. In both cases every generator-matrix column is nonzero; this is the effective length even if the column span is smaller than six. By [Kiermaier–Kurz, On the lengths of divisible codes, Theorem 1](https://arxiv.org/abs/1707.00650), the possible effective lengths of binary 16-divisible codes are the nonnegative sums of 16,24,28,30,31. Neither 41 nor 49 is such a sum: 41 lies between the possible two-summand values 40 and 44 and below the least three-summand value 48; 49 is neither a two-summand value nor a three-summand value (48 or ≥56). This excludes 214; global parity excludes 215. The criterion alone does not exclude 216: the corresponding lengths are 72 and 80, both realizable as 16-divisible lengths.

The number-theoretic connection is a proof mechanism, not a numerical identification: clipping local displacement restricts the exact allowed state space, but local budgets are not enough. Here the additional obstruction is that the parity of the resulting finite windows is forced by one global linear function. A203069 is a separate odd-composite greedy system; its 8 and 11 are not assumptions in this argument.
