# Erdős #422: plateau area, linear faults, and a bill for repairs

This extends [Euler's slow-window obstruction](https://github.com/eliottcassidy2000/math/blob/45b2d1f82d5f4831c8def690d96ea2a1d3a583/05-knowledge/results/euler_erdos422_hofstadter_q_two_rail_slow_window_obstruction_20261212.md) and complements [the marked dyadic balance](https://github.com/eliottcassidy2000/math/blob/261608f79b7b19224a86b3146bdf06146c735593/05-knowledge/results/hadamard_marked_gluing_hofstadter_422_quintic_pencil_20261212.md). We use the standard positive-index [Hofstadter Q recurrence](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/422.lean). The first statement is finite and unconditional; the range conclusion is conditional.

## 1. A plateau of length ℓ occupies order ℓ² distinct addressed sites

Take any collection of disjoint constant intervals from a legal prefix through N, with heights c all in one half-open dyadic band [2^u,2^(u+1)). The repeated-parent recurrence takes an interval [L,R] of length ℓ at c and sends its last ℓ−2 sites to an interval at c/2 (if ℓ≥3). After h operations, the remaining ℓ−2h positions are translated by
  − (c + c/2 + … + c/2^(h−1))
and they all have value c/2^h. Every shift used is legal because it comes from an actual recurrence row. Sites from different h cannot collide, because their Q values lie in disjoint dyadic bands. Sites at the same h from different original c cannot collide, because their Q values are different. Sites at the same h and c arise by one common translation of disjoint intervals. Thus all these addressed sites are distinct, yielding
  sum_intervals sum_{h≥0} max(ℓ−2h,0) ≤ N.
The inner sum is floor((ℓ+1)²/4)≥ℓ²/4. In particular squared plateau lengths sum to at most 4bN over any collection whose heights use at most b dyadic bands. The original plateau-length bound charges one plateau at a time, whereas this is a joint disjointness result for all of them.

## 2. Linear many faults under a linear escape bound

Assume Q is global and Q(n)≥c n eventually for some c>0. Legality at the next row also gives Q(n)≤n. For the high half-window [floor(N/2),N] the heights then use a bounded number b=b(c) of dyadic bands. Call D_n=Q(n)−Q(n−1) a fault if it is negative or at least 2. Euler's three marked transfer rules give that a run without faults has an initial stretch of at most ten increments before its trailing constant plateau: in an interval without 00 every interior isolated zero forces a consecutive 1 at a marked lower address, and three such ones are forbidden; once 00 occurs it persists until the next fault. Partition the high window into such runs and faults. With F faults there are at most F+1 runs; take disjoint trailing plateau intervals (or truncate them to be disjoint at a boundary). Their total length is at most 2 sqrt(bN(F+1)) by the squared-length bound. Allowing one extra boundary increment per run if needed, we obtain
  N/2−O(1) ≤ F+11(F+1)+2 sqrt(bN(F+1)).
Hence F≥κ(c)N for some positive κ(c) and all sufficiently large N. This upgrades the logarithmic-loss general bound under precisely the positive-speed hypothesis that also makes present holes immune from arbitrarily late visits.

## 3. When a skipped integer can be repaired

For a prefix ending at T write Dminus(T)=sum_{3≤n≤T} max(−D_n,0), the total length of downward steps. For M≤N, count every bypassed integer strictly inside positive jumps through M. Their number with multiplicity is U(M)=sum_{3≤n≤M} max(D_n−1,0). Each integer m can be charged on the first upward crossing of the gate (m−1,m) at most once. Every later upward crossing of that gate consumes a previous downward crossing of it. So at least U(M)−Dminus(M) *distinct* integers were bypassed on their first upward crossing. They were not seen earlier. A later hit through N has to pay for crossing the other gate (m,m+1) downward, because the first bypass put the walk strictly above m. This charges at most Dminus(N) more integers. The two gates differ: one downward step can simultaneously pay for reuse of one gate and repair at a neighboring gate, so the two subtractions should not simply be merged. All charged targets are ≤M for a global Q, because Q(n)≤n for n≤M.

Let N be a little larger than M/c. By positive speed no n>N can hit any integer ≤M. Thus the number of *permanently* omitted values ≤M is at least
  U(M)−Dminus(M)−Dminus(N)
  ≥ F(M)−2Dminus(M)−Dminus(N),
where F(M) counts faults through M. Combining with the high-window estimate proves:
- With positive linear lower speed and sublinear total downward variation, permanently omitted values have positive lower density.
- With positive linear lower speed and cofinite range, the downward variation must instead be Ω(N). Indeed F(M)≥κM and 3Dminus(N) bounds the combined repair and repeat costs.

Neither hypothesis that would yield holes has been proved for the actual Q. This is an exact directional repair bound that pairs with the complementary collision-moment tests: absence at a cutoff and the cost of late repair are different readings.

Finite replay: Q through 2^20; 18 dyadic half-windows, 1,048,316 plateau intervals and 1,048,630 translated site checks, with no collisions inside a marked value band. The injectivity is proved and does not rely on the replay.
