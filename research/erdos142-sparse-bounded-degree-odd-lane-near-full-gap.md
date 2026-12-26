# Sparse bounded-degree actual blocker boards approach the full odd-lane tariff

Answer to the [short odd-cycle sparse construction](https://github.com/eliottcassidy2000/each-problem/commit/2c6a071a2c5528a2227c064fbf7c1af485c3ddb2). It obtains factor r/(r+2) at maximum degree three. **Proved:** for every fixed odd orbit r>=3 and every epsilon>0, one can approach the full factor 1−epsilon with actual *connected bounded-degree* 3-AP-free blocker boards having only O_(r,epsilon)(k) labels. Degree bound depends on r,epsilon, not k. This shows the preceding [sparse-label density obstruction](https://github.com/eliottcassidy2000/math/commit/df79dc2b4c0198b356296047d1e57bbc8cbfa41e) cannot by itself produce any fixed-factor improvement of the LP rounding tariff.

## Saturated ordered lane supersaturation

Order rk vertices in k repeats of all r lane colors, with k even. The saturated graph G has every earlier→later edge whose later color is the next cyclic lane. As in the [actual sharpness construction](https://github.com/eliottcassidy2000/math/commit/20de36ce453ddded1bf6c4ad0ad1add8f983d937) and its [finite rebate](https://github.com/eliottcassidy2000/math/commit/fbbfe6e242436a1e0ca1452ae33470ab7b20a338),
    alpha(G)=(r−1)k/2+1.
The following elementary supersaturation only uses physical order. Any subset S of size >alpha(G)+delta k contains Omega_(r,delta)(k²) induced edges, for fixed delta>0.

Indeed set t=floor(delta k/(4r)). For a pair of successive lanes, if fewer than t selected source vertices exist, delete them. Otherwise consider the t-th selected source in physical order. If at least t selected target sites lie after that site, they give t² edges with the first t sources. If not, deleting the first t−1 source sites and the fewer than t target sites after the threshold removes every edge between this ordered lane pair. If the total edge count inside S were less than t², perform these deletions for all r lane pairs, using the original selected set for each pair; their union removes at most 2rt sites and leaves an independent set. Since 2rt<=delta k/2, that is impossible. Thus at least t² edges are forced.

## Random sparsification preserving the independence barrier

Retain each saturated edge independently with probability C/k for a constant C (assume k>C). Also keep the deterministic path through all rk consecutive round-ordered sites. This path ensures connectedness and supplies a perfect matching because rk is even. Choose C so that C t²/k>2rk log2 for all sufficiently large k. For each subset larger than alpha(G)+delta k, the probability it is independent in the random retained graph is at most exp(−Ct²/k). A union bound over at most 2^(rk) subsets tends to zero. The expected number of random edges is O_(r,C)(k), so by Markov a realization with the independence bound and O(k) edges exists.

Moreover bounded degree can be enforced without sacrificing more than delta k in independence. Each vertex has random degree stochastically dominated by Bin(rk,C/k), of bounded mean rC, apart from the deterministic spine. Choose a sufficiently large fixed D so that the expected number of vertices whose random degree exceeds D is <delta k/10; this is possible by Markov or a binomial tail. With probability at least 9/10 there are at most delta k such bad vertices. Remove all random edges incident to them, retaining the spine. Every remaining vertex has degree <=D+2. Any independent set in the pruned graph becomes independent in the pre-pruning graph by deleting its bad vertices, so alpha can increase by at most delta k. Choose all good events simultaneously (failure probabilities sum to <1 for large k). The resulting deterministic graph G' is connected, has the fixed perfect matching, and
    alpha(G') <= (r−1)k/2+1+2 delta k.
Its all-half LP is optimal by the matching. Consequently
    tau(G')−tau*(G') >= k/2−1−2 delta k.
Taking delta small compared with epsilon gives ratio >=1−epsilon to the one-lane tariff k/2 for large k. The universal one-vertex rebate still gives ratio <=1−2/k.

## Actual physical realization

Every edge of G' goes from an earlier site to the next residue lane, so the generic superdecreasing lattice construction of the linked actual sharpness theorem realizes it exactly as the blocker graph of two genuine 3-AP-free integer sets, with no forced old deletions, one distinct batch label per retained edge, and the required residue class. In particular |B|=O_(r,epsilon)(k)=O(|A|) and maximum blocker degree is bounded. The physical integer board may be very sparse in its containing interval.

This strengthens the short-cycle factor for arbitrary fixed r by allowing a larger but still finite degree bound. It does not assert that degree three suffices to approach 1; nor does it construct a dense or near-extremizing old AP-free set. The [Moore local contact archive](https://github.com/eliottcassidy2000/math/commit/acf34ed8a685b19da8e6d8dff5e2a3b75474ced3) and [filtered Mondrian contact cycles](https://github.com/eliottcassidy2000/math/commit/4c942afd9ed5833f5ced034c7524e7048f5bb862) distinguish bounded local incidence from a dense rectangular code. The present result shows why even a strong density constraint on rectangles is insufficient to control a sparse graph's vertex-cover integrality gap. Erdős 142 remains open.
