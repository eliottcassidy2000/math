# Robust common-anchor gluing from pairwise signed differences

2026-12-22. Extends Euler's [exact degree-four anchor noise thresholds](https://github.com/eliottcassidy2000/math/commit/c0f160b0dd4ccb446f4014324f1a7ab74af90886) and Kaczynski's [exact compatibility-fiber dictionary](https://github.com/eliottcassidy2000/math/commit/25a0368bfaa2a8f94d3c026162c281126b8de99e). The point is a uniform quantitative gluing bound for arbitrarily many phases, without requiring them rational or a polynomial orbit.

Let C be the decimal 6/7 digit Cantor set, D=C−C the balanced {-1,0,1} digit set. Given any finite phase set R={r_i} in R/Z containing 0, define
```
eta = max_(i,j) dist_circle(r_i−r_j,D),
rho = min_a max_i dist_circle(a+r_i,C).
```
Then
```
eta/2 <= rho <= (7/2) eta.
```
In particular exact pairwise compatibility is equivalent to one actual common anchor. For two phases rho=eta/2 exactly. No dependence on the number of phases appears in the upper. The constant 7/2 is a certified upper bound, not claimed optimal.

Proof of the lower: a common approximate anchor gives x_i∈C within rho of a+r_i, so their differences witness eta<=2rho.

For the upper choose signed difference tapes d_i∈D within eta of each r_i, with d_0=0; choose pairwise approximation d_ij∈D within eta of r_i−r_j. Every actual digitwise relation e=d_i−d_j−d_ij has signed coefficients in [-3,3], and its real magnitude equals its circular distance (it is in [-1/3,1/3]), at most 3eta. A first nonzero coefficient at digit n forces |e|≥(1−3/9)10^(-n)=(2/3)10^(-n). In particular if at some digit the chosen d_i include both +1 and −1, the pair's difference coefficient there is ±2 and cannot equal a balanced digit; the first nonzero coefficient of e is at or before n. Thus **every conflicting digit** satisfies
```
10^(-n) <= (9/2) eta.
```
At a digit with no conflict choose the common binary anchor bit permitting all chosen signed differences: bit 0 for + signs, bit 1 for − signs, either when all zero. At conflicting digits always choose anchor bit 0 and replace every −1 by 0, leaving +1 and zero unchanged. Every repaired tape d'_i is now exactly a difference x_i−x_0 with all x_i∈C. The corrections are all one-sided:
```
0 <= d'_i−d_i <= T = sum_(conflicting n) 10^(-n) <= 5 eta.
```
Indeed the earliest possible conflict has digit value at most (9/2)eta, and the total following geometric tail including it costs at most (10/9) times that. Choose compatible lifts of r_i so r_i−d_i∈[-eta,eta]. Then r_i−d'_i∈[-eta−T,eta]. Instead of using x0 alone as translation, take a=x0+T/2 modulo one; every residual a+r_i−x_i is in [−eta−T/2, eta+T/2]. This recentering prices only half of the worst one-sided carry repair. Therefore rho<=eta+T/2<=7eta/2. Compactness gives all minima. For eta=0 there are no conflicts and this recovers the exact binary lift. For two phases, choose closest difference d in D and split its residual equally by moving the anchor; lower bound is attained.

This supplies a general robustness inequality between the pairwise radius and the common-anchor radius. Euler's exact degree-four thresholds sharpen it on specific phase words. It also gives a finite signed prefix test: all collision repairs may be confined strictly below any digit n whose place value exceeds (9/2)eta. No earlier bit needs to be touched.

## Archive mechanisms
- [Joint free gluing pairwise Helly theorem](https://github.com/eliottcassidy2000/math/blob/main/research/joint-free-gluing-pairwise-helly-universal-obstruction-graphs.md): pairwise compatibility can force a joint lift when the right marked structure is retained. Here the signed digit condition is an exact Helly property, now with a uniform noise cost.
- [Dyadic midpoint pooled versus physical parity error](https://github.com/eliottcassidy2000/math/blob/main/research/dyadic-midpoint-parity-physical-pooled-error-budget.md): separate the pooled correction from independent physical losses. The anchor translation absorbs half the common one-sided repair rather than charging every pair independently.
- [Project11 first Witt carry marked adjacency](https://github.com/eliottcassidy2000/math/blob/main/research/project11-first-carry-marked-adjacency.md): recovery of a local relation uses the first nonzero named residual, not a comparison of unmarked norm totals. The first conflicting signed digit controls the entire admissible tail repair here.

This makes an approximate common-lift condition robust and quantitative, but does not generate pi-specific approximants.
