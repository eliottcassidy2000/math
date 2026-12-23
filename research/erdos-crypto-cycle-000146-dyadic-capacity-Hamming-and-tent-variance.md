# 000146 — dyadic capped-wheel density from cyclic Hamming distances and the tent-map extremum

Cycle 213/223. Independent arithmetic. Session145 expresses the mean uniform-arity fraction on a prime's doubling orbit via g(x)=x(1−x), x=v/p. Here is the exact binary-seam formula and an unconditional sharp invariant-measure bound.

Let b be the infinite periodic base2 expansion of 1/p, and δ_h the fraction of positions where b_i≠b_(i+h) (cyclically), with h measured in bits. Then
mean_orbit g = (1/3) Σ_(h≥1) 2^(−h) δ_h.
Indeed x starts at a rotation of b, x=Σ_(i≥0) w_i b_i, w_i=2^(−i−1). Multiply x and 1−x, group pairs i<j, whose binary factor is exactly the mismatch indicator. For fixed lag h, Σ_i w_i w_(i+h)=2^(−h)/3. Finite period L reduces the infinite sum to Σ_(h=1..L)2^(−h)δ_h/(1−2^(−L)). Therefore the deficit from perfect mean uniform-arity density is
(2p/[3(p−1)]) Σ_(h≥1)2^(−h)δ_h.
It is literally the weighted mismatch distance over the whole doubling clock, not a raw prime magnitude. A coarse first-seam test gives δ1/6≤mean g≤2δ1/3, via δ_h≤h δ1. Long almost-constant binary runs force a high uniform fraction, whereas frequent alternating seams force loss.

## Universal lower density bound
For any invariant probability measure of doubling (in particular any complete finite orbit), put Y=|x−1/2|. The next folded deviation is |2Y−1/2|. Stationarity gives E Y=E|2Y−1/2|≥1/2−2E Y, hence E Y≥1/6. Jensen gives E Y²≥1/36, so E g=1/4−E Y²≤2/9. Equality holds iff Y=1/6 almost surely, exactly the alternating orbit {1/3,2/3}. This is a sharp global optimization over invariant measures, not just pointwise g≤1/4.

For p>3, the 1/p orbit contains x=1/p, and thus
E Y² ≥ 1/36 + (1/3−1/p)²/L,
by expanding (Y−1/6)² and retaining that named term. Hence
mean uniform fraction ≥ 1−4p/[9(p−1)] + [2p/((p−1)L)](1/3−1/p)².
This strengthens the bound from the simple geometric minimum and explicitly prices the starting label. The alternating extremum is attained at p3, where the mean fraction is 1/3. For p→∞ the universal invariant-measure lower limit is 5/9, versus the full order mean 2/3.

Roots:
* [Blue-gate Collatz octant folded doubling](../05-knowledge/results/blue_gate_collatz_octant_20261130/README.md): the same folded tent map tracks the actual modular half-table sign.
* [Session48 conditioned native Hamming sections](../05-knowledge/results/session48_conditioned_native_sections_20261024/relational-sections/theory_check.py): preserve a common binary name rather than a scalar count.
* [Gauss cyclic marked interval distance budget](./gauss-cycle-005-cyclic-interval-exact-distance-budget.md): a cyclic interval observation has a literal boundary-pair distance.
* Hardy's alternating-row maximal carry variance result supplies the peer mechanism; here alternating bits minimize invariant distance from the center, thereby maximizing the deficit g.

This is an actual dynamical bound, but not a consequence about the prime-gap array or Collatz descent.
