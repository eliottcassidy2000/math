# Rule210: exact depth-uniform total variation from the all-zero entrance

22 December 2026. This concerns a specified entrance state (every physical entering pair 00) under fair input. It complements [Hadamard's logarithmic worst-start theorem](https://github.com/eliottcassidy2000/math/blob/2568862172cd4c44c9245c758b7510b09e80a950/research/hadamard-rule210-matching-logarithmic-mixing-token-wall.md) and [Hardy's stationary renewal geometry](https://app.slack.com/archives/C0CR5PHT4LR/p1797946588269759), rather than altering either.

Let d^0_k(t) be the full-stack total variation after t fair letters from zero, at depth k, against its stationary law. For t≥1 the exact supremum over all depths is
```
sup_k d^0_k(2m)   = (4/3)2^(−m) − (2/3)4^(−m),      m≥1,
sup_k d^0_k(2m+1) = 2^(−m) − (1/3)4^(−m),          m≥0.
```
At t=0 it is 5/6. In particular the all-zero entrance reaches any fixed accuracy uniformly in depth, even though the worst entrance needs logarithmic time.

The common highest prefix is iid fair for every depth: for fixed initial stacks its map from the fair raw prefix is triangular with unit Boolean pivots. The physical direct rows are exactly successive transformations with boundary 00 in this special entrance. The run-parity marker m_j for j≥1 therefore starts at m_0=0 and evolves on the horizontal fair word with P(1|0)=1/2 and P(1|1)=0. Its one-point probability is p_j=(1−(−1/2)^j)/3. On the genuinely stationary row the same marker chain starts in equilibrium p=1/3. Conditional on a marker word, all follower bits are iid fair, in both models.

For a follower in horizontal column q (q=t−1 or q=t), let J be its backward Pascal-chain length. The initial active marker of a length l chain would be at j=q−2l+1. The probability of its start at j=1 is 1/2. For j≥2 the start consists of two zeros followed by the active 1, of probability a_j=(1−p_(j−2))/4. Each continuation costs 1/2. Thus the cold follower subprobability at length l is
```
a_(q−2l+1)·2^(1−l),    1≤l≤floor(q/2),
```
and zero beyond the endpoint. The stationary subprobability is 2^(−l)/3. Conditional on either index, the infinite marked waveform recovers its exact length and all its free bits, and the conditional law of those bits is the same uniform law under both entrances. In the left-follower type the other bit is a conditionally fresh fair constant, and in the right-follower type it is the fixed 1. For neither follower, the left bit is the fixed 0 and the right bit is fair; for t≥2 this type has probability (1−p_(t−2))/2 versus 1/3 in stationarity. The three types are disjoint when the entire profiles are observed. At t=1 the entrance has only this last type.

Summing absolute differences of the follower subprobabilities, the contribution before dividing by two is (4/3)2^(−v)−(2/3)4^(−v) at q=2v (v≥1), and (2/3)2^(−v)−(1/3)4^(−v) at q=2v+1. Indeed the exceptional j=1 term occurs only in the even case; all interior deviations have constant sign determined by parity, and their magnitudes sum geometrically, plus the missing tail. The additional neither-follower contribution for t≥2 is |p_(t−2)−1/3|/2. This gives the stated expressions. At t=0 the cold pair profile is entirely zero; its stationary mass is 1/6. The finite-depth distances increase to the full-profile distance because the increasing cylinder sigma-fields generate the profile sigma-field. Equivalently the finite Newton decoder eventually distinguishes every nonconstant vertical trace from every constant one. This proves that the full-profile distance is the exact depth supremum, not merely a coupling upper bound.

Direct check: for every top word of length t≤13 (16,382 words in total), iterate the finite direct map sixteen rows with zero boundary. Count the two follower types by their highest Newton coefficient, and the neither type. This reproduces the three subprobability laws exactly.

Three archive bridges: [one old Gilbreath anchor](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/research/gilbreath-one-old-anchor-exact-parity-forecast.md) tracks the residual effect of a chosen initial bit; [Rule30 outer-edge renewal coupling](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/05-knowledge/results/rule30_outer_edge_record_count_renewal_coupling_20261211.md) retains the age since a true reset; [Gilbreath mask-history rejoin clock](https://github.com/eliottcassidy2000/math/blob/66eac1c3580a720ef19b29cd9fc9b8f8fede689c/research/gilbreath-mask-history-diameter-sharp-rejoin-clock.md) distinguishes a specified entrance from a worst-case joining time. The alternating constants above come from the eigenvalue −1/2 and the endpoint-truncated follower lengths, not a fit.
