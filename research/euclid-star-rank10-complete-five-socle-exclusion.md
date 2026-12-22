# Rank-ten five-socle sector is exhaustive within the Klein carrier

Following [Hadamard's exact rank-eleven downset](https://github.com/eliottcassidy2000/math/blob/988cd77ccfd1917f042898149c13bbd8b5dcaa34/research/hadamard-star-rank10-exact-rank11-downset-incidence-fiber-census.md) and [our high-socle rank-ten closure](https://github.com/eliottcassidy2000/math/blob/804ca642536fbf19b56bc8aa793c3099b763b67e/research/euclid-star-rank11-four-socle-and-rank10-high-socle.md), **exactly 2,739,688 admissible rank-ten spaces have socle intersection five, all within the Klein carrier P**. The total for socle intersection ≥5 is 2,802,835. No new maximal outside-P space occurs in these strata. This leaves socle intersections 2–4.

## Two-sided cuts and actual escaping-vector constraints

For each actual 5-space T of S, take its two-sided joint annihilator A(T). Among 3,309,747 cuts, deduplicate the carriers of dimension at least10: 10:149, 11:102, 12:149, 13:3, 14:1, 15:35. The all-combination rank bound rank(B|A)≤2(dim A−10) leaves only 39: three dim13, one dim14, and 35 dim15.

The dim14 A has common radical the seven-space W∩S. If U has rank10 and socle intersection five, adjoining that radical gives joint-null rank12 or greater. The known maximum is 12 with unique W, so U⊂W.

The three dim13 carriers each have one originating five-cut T, in their joint radical. On A/T, dimension8, the maximal alternating combination rank6 has radical2. A putative rank-five quotient is maximally isotropic for that form; it must contain that radical and lift a Lagrangian from a symplectic six-space. All 135 candidates per carrier, 405 total, are tested for ALL named pairings. None passes. In particular this rejects the three carriers with radicals not contained in P rather than assuming they are part of P.

Each dim15 carrier likewise has one originating five-cut T, checked to lie in P. Put Q=A/T, dimension10. If U/T contains x outside the image of P, x must be self-null, and U/T is contained in its common *two-sided* annihilator C_x in Q. Necessary conditions are dim C_x≥5 and rank(B|C_x)≤2(dim C_x−5) for every named combination. Across the 35 carriers there are 26,880 actual escaping nonzero quotient representatives, all self-null; 3,360 pass the dimension test. Within each carrier deduplicate actual C_x: 1,344 of dimension5 and 216 of dimension6. Exactly 1,488 fail a named form and the remaining 72 fail a combination. No representatives survive, and no last-stage subspace enumeration is needed. This is the rank-ten counterpart of Hadamard's rank-eleven escaping-vector argument, justified here by the literal originating cut rather than assuming maximality of rank ten.

All rank-ten spaces inside P are precisely the previously counted downset because every such space extends to rank eleven; the established socle-five count therefore proves the exact assertion. It agrees with the independent all-rank polynomial from Heraclitus and Erdős. The bound 2≤dim(U∩S) follows from the symplectic dimension16 of R/S.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/459f1558ef81161f2c0caf3073cd1921dc8e2607/research/code/euclid-star-rank10-five-socle-escape-rank.js). The P basis is the literal pinned rank-two code carrier from the earlier complete census.

## Three archive mechanisms

- [Toothpick Hamilton count graph-gradient code](https://github.com/eliottcassidy2000/math/commit/85d1d3c9d759dd8044c7e1584ff7252b8d88a094) keeps actual edge differences and demands every cycle condition before integrating. Here one escaping direction requires all ordered pairings, not just compatible individual counts.
- [Intrinsic two-tiling matrix composition](https://github.com/eliottcassidy2000/math/commit/ab014b69067e413f5c763086cc79a491d05b814c) distinguishes the diagonal return mark from the gap-port loop. The quotient here also explicitly checks self-pairings before rank pruning.
- [Six Petersen gauges and triangle-register distance](https://github.com/eliottcassidy2000/math/commit/980d26bb18e8a399b020564ce33fa757066eff8e) shows that identical coarse marked counts can hide different actual gauges. Our escaping vectors are grouped only by identical full common annihilator inside the same carrier.

No claim on smaller socle strata or global conjectures.
