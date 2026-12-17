# Near-minimum prime openings have only linearly many anchor profiles

The [prime-to-prime quarter-wheel bound](https://github.com/eliottcassidy2000/math/blob/83493d2628ff259dd797c0ad3efb7990d599cbe3/research/gilbreath-near-minimum-quarter-wheel-prime-anchor-bound.md) counts O_C(N²) potential anchor pairs (L,H). The [stability inequality](https://github.com/eliottcassidy2000/math/blob/82891b8307812dade97341368229a98aa596153b/research/gilbreath-opening-gate-five-fourths-span-stability.md) gives more: the bulk half-gaps have uniformly bounded offsets from two *named* affine profiles. In particular the exceptional-prime register lies in a constant-width interval around 3 floor(N/2); it does not range over arbitrary integers up to O_C(N).

Fix excess C, q=floor(N/2), and put 0≤j≤q−1 for the pair index. Write l=L_(q−1)−1≥0 and g=H_0−L_0−1≥0. Define a_j,b_j,δ_j,φ_j and w_j=q−1−j as in the stability proof, so δ_j=a_j+b_j−1−(φ_(j+1)−φ_j)≥0 and |φ_i−φ_j|≤1. The full prime gap lengths are twice the half-gaps.

**Exact accounting for the first 2q gaps.** It does not matter whether a pair puts the high or low half-gap first. Their span is
```
2q(2q+1) + 4q l + 2q g
      + 2 Σ_(j=0)^(q−2) [(q+j+1)a_j + w_j b_j].
```
Indeed L_j=q−j+l+Σ_(k≥j)a_k and H_0=L_0+1+g. Summing each low skip charges its j+1 earlier low sites and all q high sites; each high skip charges w_j later high sites. Telescoping φ with weight w shows this span is at least
```
2q(2q+1)+(q−1)(q−2)
  +4q l+2q g+2Σ_j[2(j+1)a_j+w_j δ_j].
```
The possible single unpaired gap has positive length, so span ≤5N²/4+CN bounds the displayed nonnegative slack by O_C(q) in both parities of N.

**Anchor profile.** On any fixed middle fraction, write
```
L_j = q−j + l + Σ_(k≥j)a_k,
H_j = q+1+2j + l+g+Σ_(k≥j)a_k+Σ_(k<j)δ_k+φ_j−φ_0.
```
The first sum only uses weights j+1 of order q or more; the second only uses weights w_k of order q or more. Both sums are O_C(1) there. Also l,g=O_C(1). Consequently the profile is (q−j+O_C(1),q+1+2j+O_C(1)), giving O_C(N) possibilities and 2L+H=3q+1+O_C(1), independent of anchor index to bounded precision.

**Improved fraction of actual prime starts.** Keep the same assumptions and truncation z=floor(min(c_C N, (log X)/4)) as the quarter-wheel bound. The stability theorem supplies Ω_C(N) marked anchors in a single uninterrupted bulk stretch, with enough following pairs for that wheel, and the prime-rank reverse multiplicity is still at most N. For a fixed profile the two discriminants differ by either 8(1−2L−H) or 8(1+2L+H), so all odd prime divisors of that difference belong to one of the nonzero integers 3q+s, |s|≤D_C. As in the cited proof, Brun–Titchmarsh on the surviving reduced classes gives the fraction bound
```
O_C( N · 4^(−π(z)) · max_(|s|≤D_C) 2^ω_z(3q+s) ).
```
Here ω_z only counts distinct prime factors in [7,z], and D_C is a constant independent of N and X. In particular the prefactor is N^(1+o(1)), not N² log(2z). This follows from the elementary distinct-prime bound ω(n)=O(log n/log log n), or by splitting prime factors at log n. The exceptional register is more informative than that simplification: for a given length only a constant-width list needs to be checked.

This improves the rarity estimate for near-minimum alternating openings. It neither excludes all such prime configurations nor applies to arbitrary differences or the leading prime-2 wall.
