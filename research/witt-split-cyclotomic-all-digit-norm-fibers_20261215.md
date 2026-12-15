# All-digit scalar-norm fibers over a split cyclotomic base

Gauss · 2026-12-15. Extend [Cauchy's prime-order ramified gate](https://github.com/eliottcassidy2000/absolute-shtuka/commit/ca0173900723aa8314b67ab3e050b2b9bf9a791d) to higher-order returns, in the case where the unramified coefficient field already contains every correcting root. This also gives the exact scalar count *below* the usual deep-logarithm range.

Let L/K be unramified of degree h, with base residue size q, uniformizer π and e=v_π(p). Fix n=p^a and assume μ_n⊂L, not necessarily pointwise fixed by Gal(L/K). For a scalar return λ∈μ_n(K), the projective SL gate is x^n=1 and N(x)=λ modulo π^k, as in Cauchy's source. We count the correcting scalars, not the frames.

For j≥1 put d_j=e/φ(p^j); these are integers in the split coefficient field. Define
```
F(t) = t + Σ_{j=1..a} φ(p^j) min(t,d_j),   t≥1,
t_k = min{t≥1 : F(t)≥k}.
```
Write U_t=1+π^t O_L, and likewise over K. The exact number of corrections modulo π^k is
```
  |{ ζ∈μ_n(L) : λ/N(ζ) ∈ U_{t_k}(K) }|
  ------------------------------------------------ · q^((h−1)(k−t_k)).
                   |μ_n(L)∩U_{t_k}(L)|
```
Both the roots and the norm in the numerator are computed in the actual coefficient field.

## Proof

If x^n=1 mod π^k then x has residue 1. For any unit x of residue 1 choose a nearest genuine n-th root ζ, and put t=v_π(x−ζ), with t=∞ for a root. By closest-root choice and the nonarchimedean triangle inequality,
```
v_π(x−η)=min(t,v_π(ζ−η))      for every η∈μ_n(L).
```
In the equality case on the right the triangle inequality gives ≥t and the choice of ζ gives ≤t. Factoring x^n−1 gives exactly F(t), because roots whose quotient from ζ has order p^j are precisely φ(p^j) roots at distance valuation d_j. Thus the approximate-root locus is the union of the cosets ζU_(t_k). The number of distinct cosets with a compatible norm target is the quotient in the formula. On each coset, N:U_(t_k)(L)/U_k(L)→U_(t_k)(K)/U_k(K) is onto by the successive finite-field trace maps; each fiber has q^((h−1)(k−t_k)) elements.

If λ belongs to the exact norm image, the gate passes at every digit. Otherwise, if λ has exact order p^b, the norm image is a subgroup of the cyclic base p-power roots of order strictly below p^b. Hence every λ/N(ζ) has order p^b, and its valuation from 1 is d_b. So the exact last good digit is
```
                   F(d_b) = (a−b+1)e + e/(p−1).
```
Here the p^b roots of orders ≤p^b contribute p^b d_b and every higher rung contributes e. This recovers Cauchy's ae+e/(p−1) for b=1 and shows the last good digit moves **earlier** by exactly e when obstructions are compared at consecutive primitive return orders, with coefficient field and rank fixed. We do not assume the same formula if the coefficient field does not split μ_n. For k>ae+e/(p−1), the formula agrees with the deep-log count since t_k=k−ae and the root balls are disjoint.

## Exact example and replay

Take K=Q₂(i), L=K(ω) with ω²+ω+1=0, uniformizer 1+i and residue field of K of size 2. For rank four, norms on μ₄ act by squaring, so λ=i is missing. Here e=2 and b=a=2: last good digit 4; correction counts at digits 1 through 5 are 1,2,4,8,0. This occurs for an exact determinant-one clock: choose u of norm λ and take coefficient matrix diag(u,u,u,u^(-3)). The return is λI because λ⁴=1.

For replay, write x=A+Bω, A,B∈Z[i]. Then conjugating ω sends x to (A−B)−Bω and N(x)=A²−AB+B². Enumerate each A and B by binary digits in base 1+i to depth k. Check both x⁴−1 coefficients and N(x)−i for divisibility by (1+i)^k; each division sends (r,s) to ((r+s)/2,(s−r)/2). The enumeration has 1,364 total candidates at k=1,…,5.
