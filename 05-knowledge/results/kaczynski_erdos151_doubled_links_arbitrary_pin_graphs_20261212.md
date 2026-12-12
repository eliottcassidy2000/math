# Doubled frozen links over arbitrary graphs: an exact repair law

December 12, 2026. Extends [Euler's doubled-necklace spectrum](https://github.com/eliottcassidy2000/math/blob/8c668f3471b8e18e621f9d52b153b34a3ce337ad/05-knowledge/results/euler_erdos151_odd_rank_doubled_necklace_repair_spectrum_20261212.md) to any finite simple connector graph. Replace each base edge by two internally disjoint active alternating paths, one even and one odd in length; keep all their interiors disjoint. Lengths two and three give a physically triangle-free link for any base graph, even one having triangles. The result concerns frozen-link repair, not unrestricted Erdős #151.

**The worst repair count on a connected base with m edges is exactly floor(m/2)**, regardless of cycles or degree. Under uniformly independent active old-color choices, the entire law is an orientation-degree partition function, and its mean and variance depend only on endpoint degrees. For fixed regular degree at least two, the centered repair count has a Gaussian limit on every sequence of graphs tending to infinity, with no girth hypothesis.

## 1. Each doubled route spends a pin at one end

The opposite path parities forbid two endpoint pairs differing in exactly one bit. Their two indicators sum to one if the coordinate on which they agree takes that forbidden value, and zero otherwise. Thus each base edge chooses exactly one endpoint to receive its pin, and one forbidden bit. All four pin choices are realized once among the four active sign patterns.

Let n_+(v), n_−(v) count the two kinds of incoming pins at v. Each terminal can be set independently to avoid as many as possible. A violated active path costs exactly one repair on its private edges, so the optimum is
```
                 R = sum_v min(n_+(v),n_−(v)).
```
Fixing orientations, adversarially balance the two signs at each terminal. This attains sum_v floor(d^-(v)/2), or (m minus the number of odd indegrees)/2. In a connected graph any prescribed indegree parity vector summing to m mod 2 is realizable: pair vertices at which an initial orientation misses the target parity, and reverse a path between each pair, toggling its endpoints only. Thus the fewest odd indegrees is zero if m is even and one if m is odd. The general disconnected result is the sum of floor(m_C/2) over components C.

For connected base cycle rank b=m−n+1, the doubled kernel has rank r=m+b. Its exact gap below the universal floor(r/2) bound is therefore floor((m+b)/2)−floor(m/2). Within this family, equality occurs on base trees, and on unicyclic bases with even m. Base orientations on their own do not determine the optimum, because the pin signs are still needed.

## 2. Exact random law and moments

Uniform active sign patterns make pin endpoints and pin signs independently fair. Conditional on the orientation, all vertices' incoming signs are independent of those at other vertices. Define
```
  F_d(z) = 2^(-d) sum_(j=0)^d binom(d,j) z^min(j,d−j).
```
The complete probability generating function is the average over all orientations of product_v F_(d^-(v))(z).

For the closed second-moment formula put B_d=binom(2d,d)/4^d. For degree d≥1 the contribution R_v has
```
  E R_v   = d/4 − d B_d/2,
  E R_v²  = (d²+3d)/16 − d² B_(d−1)/4.
```
Isolates contribute zero. For adjacent u,v of degrees d,e, respectively,
```
  Cov(R_u,R_v) = −(1−B_(d−1))(1−B_(e−1))/16;
```
nonadjacent vertices are independent. This recovers mean L/8 and variance 5L/64 on the cycle.

To prove these identities, write R_v=(D−|Z|)/2, where D counts its incoming pins and Z is their signed imbalance. Here D is Bin(d,1/2); Z is a lazy symmetric walk with step probabilities (1/4,1/2,1/4). Its return probability is B_d, since each step has the law of half the sum of two independent fair signs. Also E|Z|=d B_d: at each step the mean absolute displacement grows by half the previous return probability, and the proposed expression satisfies that recurrence. We have E Z²=d/2 and E D²=(d²+d)/4. Conditioning on whether a specified edge sends a pin gives E[D|Z|]=(d/2) E|Z_(d−1)+1|=(d²/2)B_(d−1), since for a symmetric integer walk adding one changes the expectation by its mass at zero. The marginal moment formulas follow by expansion.

For an adjacent pair, condition on the orientation of their shared edge. Given that orientation, their costs use independent random pins. An incoming pin raises the conditional expected cost by (1−B_(d−1))/2 at a degree-d endpoint: it raises the cost exactly when it joins the strict minority among the previous signs. The two orientation indicators are complementary fair bits, with covariance −1/4. This proves the formula, including the sign. It is an exact locality effect of the *same* physical edge, not an independence approximation.

## 3. An all-regular Gaussian law

Fix d≥2 and let n grow through any d-regular simple base graphs. The formulas give exact mean n μ_d and variance n σ_d², with
```
  σ_d² = Var(R_v) − d(1−B_(d−1))²/16.
```
It is strictly positive: conditional on the orientations, a vertex with exactly two incoming pins has sign-conditional variance 1/4, and that event has probability binom(d,2)/2^d. Conditional vertex variances add. Thus σ_d²≥binom(d,2)/2^(d+2).

For completeness, the cumulant argument needs no mixing assumption on the graph. The base is a dependency graph of maximum degree d for the vertex contributions. A joint cumulant of order k vanishes whenever its k occurrences split into two independently supported groups; this follows by factoring their joint moment generating function before taking its logarithm. For fixed k the number of connected k-tuples (allowing repeats) is O_{d,k}(n), and each individual cumulant is bounded since each cost lies in [0,d]. Thus every standardized cumulant of order k≥3 tends to zero. The standardized moments tend to the Gaussian moments, which determine the normal law. This proves the asserted limit, including on graphs with many short cycles or disconnected regular components.

Three archive cues: [delayed copy covariance](https://github.com/eliottcassidy2000/math/blob/c3f544b1c9547e65055050e12532c10325a39cbc/05-knowledge/results/hadamard_iid_copy_covariance_order_dissipation_20261212.md) suggested conditioning on the one genuinely shared choice; [the ratio-three central row](https://github.com/eliottcassidy2000/math/blob/c2c37e5ba043ea63d5b923b467ae7eea3ccce79e/05-knowledge/results/binomial_ratio_three_farey_sieve_all_gaps_20261210.md) suggested retaining the exact central binomial mass instead of expanding it too early; [the marked 23-tap parity code](https://github.com/eliottcassidy2000/math/blob/a1afbc495b62a4307fa048eea62b7a56f45b263c/05-knowledge/results/grh_orientation_code_universal_halfplane_support_23_20261210.md) suggested separating a feasible parity target from the subsequent sign balance. The exact repair theorem only applies to disjoint private paths as specified above.
