# Exact five-label ternary fault budgets when repeated seams are allowed

**PROVED**, for fixed banks and independently faultable replies, with no trusted header. The [dual-factorization code](https://github.com/eliottcassidy2000/math/blob/40a8c91144ca9fff600e4afa5773847831782f98/research/heraclitus_tournament_ternary_seam_fault_distance_dual_factorizations_20261215.md) gives the 15 seam values as ternary edge labels on K6 whose six incident sums agree. [Parmenides's distinct-read theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/183286609e517d83b513c01b00b7524c711da947/abstract-concepts/tournament-ternary-adaptive-erasure-nine-and-ten.md) shows that a lie plus an erasure is impossible with distinct reads, even adaptively. [Shannon's twelve-read theorem](https://github.com/eliottcassidy2000/math/blob/cd7bb97baa78876d92734210f63555d37790683a/research/tournament_ternary_one_lie_exact_adaptive_twelve_20261215.md) concerns one lie and distinct adaptive addresses. The present comparison permits repetitions but fixes the bank before any reply.

For distance demand D=2e+s+1 (e wrong replies and s erased replies), the sharp length is
```
10  if D=1;
11  if D=2;
5D  if D≥3.
```
In particular one lie plus one erasure costs exactly 20 fixed queries; two lies cost exactly 25. Repetitions are separately faultable, not copies of a single failed measurement.

## Proof

Every ternary input difference is the difference of two binary boards. Thus protected reconstruction requires Hamming distance D on the entire linear code, with integral nonnegative multiplicity on each of its 15 edge coordinates. The clean rank is 10, so D≤2 requires lengths at least 10 and 11 respectively by puncturing; the previous fixed distinct banks attain them.

The indicator of every perfect matching of the dual K6 is a codeword. There are 15 matchings; each edge lies in three. If a bank of total length L gives every matching weighted distance at least D, averaging gives 3L≥15D. The bound holds independently of which seams are omitted or repeated.

Use these three banks, with an arbitrary named vertex v of the dual K6:
* D=3: all 15 edges once.
* D=4: all 15 once, and the five spokes at v once more. Every minimum word is a perfect matching, so gains exactly one. Heavier words already have weight at least four.
* D=5: all 15 twice, except the five spokes at v only once. Every perfect matching then has weight five. Every weight-four word is an alternating 4-cycle, so at most two of its coordinates are spokes; it has weight at least six in this bank. Every heavier word retains at least one read on each nonzero coordinate.

To verify the weight-four assertion: if the support has an isolated vertex, all incident sums vanish, so a nonzero support vertex cannot have degree one. Four edges can then only form a 4-cycle, whose values alternate. If all six vertices occur, the support is a forest with two components: either two 3-vertex paths or a 4-vertex tree and a single edge. Their leaves require the common incident sum s≠0; a 3-vertex path would give 2s at its center. In a 4-vertex path the middle edge is forced to zero, while in the 4-vertex star the center would have 3s=0. None is a four-edge support.

Now add all 15 edges once to any bank to gain at least three units of distance. Starting from D=3,4,5 therefore attains L=5D for every D≥3. At D=4, if all 15 seams must be used, the only optimal upgrades are the five edges of a star: averaging forces exactly one upgrade in each perfect matching, forbidding repeated upgrades of one edge or two disjoint upgrade edges. Five pairwise intersecting edges form a star. No analogous classification for arbitrary length-20 multiplicity banks is claimed here.

**Adaptive upper with erasures.** One can repeat the erased query until it returns a symbol and feed each nonerased reply into Shannon's distinct twelve-read strategy. This gives at most 12+s queries for one lie and s erasures; optimality in the repeated adaptive model is not implied by the distinct-address lower bound.