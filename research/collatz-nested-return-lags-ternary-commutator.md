# Two Collatz return lags on one seed: an affine commutator veto

Let U and W be successive named odd-to-odd words and use normalized table coordinates Y=ε(4n+ε) on either rail. Write their affine maps F(Y)=aY+b and G(Y)=cY+d. Each word contains at least one odd move, so a,c are in 3 Z_(3), and all denominators are powers of 2. Compare **the two actual prefixes U and UW**, not two alternative words from the same seed. Set
```
Δ₁=F(Y)−Y,       Δ₂=G(F(Y))−Y,
K=(a−1)d−(c−1)b.
```
Then the exact common-seed rule is:
```
Δ₁≡0 mod 3^p and Δ₂≡0 mod 3^q
    is realizable iff min(p,q) ≤ v₃(K).
```
When realizable, the density within the full named dyadic word is **3^(−max(p,q))**. If either precision exceeds a finite v₃(K), the other displacement has valuation **exactly** v₃(K). This gives a different-lag obstruction, beyond the [shared displacement at rotated copies of one return](https://github.com/eliottcassidy2000/math/blob/9415e22aa5668641c946154236ac9136b9bf560a/research/ramanujan_collatz_rotated_returns_ternary_suffix_tariff.md).

## Eliminate the common seed

The ordered carry is just the constant affine commutator F∘G−G∘F. In particular,
```
(a−1) Δ₂ − (ca−1) Δ₁ = K.
```
The two displayed coefficients are 3-adic units. The unique 3-adic roots y₁,y₂ of the two displacements differ by a unit times K. Their required residue cylinders intersect exactly when their centers agree at the smaller precision; a nonempty intersection is one residue at the larger precision. Every such ternary cylinder lifts with the entire named dyadic word by CRT. If one displacement is closer to zero than K, the identity forces the other to carry K's first nonzero digit. This rule uses the same seed and does not imply that the returns are close at the real place.

There is a real companion without a residue assumption. If Y,F(Y),G(F(Y)) all lie in an interval of width L in this same signed normalization, then
```
2|K| ≤ L ( |a−1| + |ca−1| + |ca−a| ).
```
Indeed the identity has zero-sum coefficients (ca−a), −(ca−1), (a−1) on those three heights, and their positive coefficients sum to half the sum of their absolute values. This gives a named lower bound on the width needed for the two actual prefixes to return to one band, rather than combining marginal phase tests.

## Two consecutive hop lengths

For F=F_u, G=F_v the [adjacent interchange formula](https://github.com/eliottcassidy2000/math/blob/93b64da8254a2b871ff62f431cdef7c095d3fd18/research/collatz-adjacent-hop-swap-sharp-ternary-depth.md) gives v₃(K)=0 for opposite parities, and 1+v₃(u−v) for distinct lengths of the same parity.
* For (u,v)=(1,7), both the one-hop and two-hop returns can be zero mod 9, but not both mod 27.
* The + example 13283→19925→467 has these exact hop lengths. Its first difference is 6642 (divisible by 27), and its second difference from the start is −12816 (divisible by 9 but not 27). The − example 541→811→19 does the same, with differences 270 and −522. The same divisibilities hold for signed table labels, which multiply differences by a unit at 3.
* Equal-length hops give K=0; in that case the strongest demand alone controls the entire joint return register. This is the exact distinction between repetition and a changed word when comparing return congruences, not an escape theorem.

The kernel is a two-row instance of the [residue-tree precision atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md): a shared start leaves a determinant obstruction after projection. For completeness, several named prefixes with at least one odd move can be tested by the same pairwise root-center condition, since a finite family of nested-or-disjoint 3-adic balls has a common point exactly when all pairs intersect.
