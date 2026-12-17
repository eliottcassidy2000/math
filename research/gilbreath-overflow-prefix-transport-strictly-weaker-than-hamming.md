# Prefix transport for the reflected matcher, without letterwise agreement

[Shannon's block Hamming transport](https://github.com/eliottcassidy2000/abstract-structures/blob/32ec427748c3dc02aa73751a578988002a531bff/abstract-concepts/gilbreath-overflow-hamming-block-transport.md) pays for altered letters. One can instead pay for a shift of the reflection wall. The distinction is real: an explicit tape law with a fixed positive distance from fair words still has the fair quadratic coefficient.

For a sign word x let S_x(j)=Σ_(i≤j)x_i. Denote by R_h(x) the maximum of Σσ_i x_i−2h·#switches over sign strings σ (initial sign free). For words x,z of common length L, let d=max_{0≤j≤L}|S_x(j)−S_z(j)|. Then for h>d,
```
R_(h+d)(z)−2d ≤ R_h(x) ≤ R_(h−d)(z)+2d.
```
Indeed split a candidate σ at its k switches. On each of its k+1 constant intervals the two signed contributions differ by at most 2d, because the discrepancy is the difference of the prefix error at its endpoints. Subtract the switch cost and maximize. This bound needs neither a probabilistic assumption nor close agreement site by site.

For clipped walks started at zero, R_h=O_h+|Y_L| at integer h. Consequently under a coupling of empirical length-L blocks to a symmetric stationary Markov reference of correlation ρ, **if every paired block has prefix discrepancy at most integer d<h**, the actual unreset whole tape obeys
```
v/[2(h+d)+v] − O_ρ((h+d+1)/L)
  ≤ O_h/N ≤
v/[2(h−d)+v] + O_ρ((h+d+1)/L),
v=(1+ρ)/(1−ρ).
```
To see this, use the deterministic comparison blockwise, the [finite Markov expectation](https://github.com/eliottcassidy2000/math/blob/d5bb6cab39042b5dccb38640836f0aa39eecc1bb/research/gilbreath-correlated-matcher-exact-variance-and-seam.md) at the two shifted walls, R_h−O_h∈[0,h], and Shannon's at-most-h cost to restart a block from zero. Thus d=o(h), L/h²→∞ suffice in this bounded-prefix formulation. Neither bounded-prefix nor Hamming transport implies the other as a finite condition: many sparse edits can build a large prefix displacement.

## A strict separation on zero-bias tapes

Start with an iid fair sign word of even length and sort each disjoint adjacent pair with + before −. Pair totals are unchanged. Every prefix sum changes by at most 2, and paired words may differ at a density 1/4 of sites. In fact *every coupling* to a fair word needs per-site expected Hamming distance at least 1/8: each of the L/2 disjoint pairs has probability 1/4 of being −+ in the fair word, and that pattern never occurs within a sorted pair. The reflection squeeze gives the fair quadratic bonus 1/4 nevertheless. Use even L→∞ first, then h→∞, or L/h²→∞. The deletion comparison converts the ideal-switch claim to the same small-λ coefficient for the alternating half-gap matcher. For the opposite separation, changing a consecutive prefix of k minus signs to plus signs gives Hamming fraction k/L, but prefix discrepancy 2k; take L≫h³ and k=h to disprove the implication from Shannon's sufficient condition to this bounded-prefix condition.

The arithmetic question is whether prime blocks can be compared in cumulative sums, without matching sign words. No such prime estimate is proved here. This gives a different target from controlling the lag-one interaction on a single deterministic strip.

Archive analogues, not arithmetic equivalences: [Steiner hexagon thin-line refinement](https://github.com/eliottcassidy2000/math/blob/9cd87f6109bb16008a2edcd3296027d97dfc4f10/research/fermat-steiner-hexagon-write-lattice-degree-two-refinement.md) splits internal degrees of freedom while keeping the boundary; [Heawood erasure torsion](https://github.com/eliottcassidy2000/math/blob/04a48120501870767e0e8e21ede9d63119e46ec7/research/weil-heawood-erased-graph-syndrome-torsion-all-supports.md) illustrates why equal defect counts are not equal charges; [signed perimeter holonomy](https://github.com/eliottcassidy2000/math/blob/9570483410d7508115b3b11d0c28f0d5b80cbab0/research/ramanujan-relative-perimeter-path-gcd-and-signed-holonomy.md) separates endpoint cancellation from an actual path phase. Here pair sorting proves that changing order locally can preserve the cumulative quantity a wall can see.
