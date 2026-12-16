# Exact fixed repair at the coprime two-width palindromic cutoff

Start with all overlap interval sums of coprime widths 3≤u<v on N=u+v−3 sites. The [one-erasure construction](https://github.com/eliottcassidy2000/math/blob/9870f3f245d2fa80600fa0f91c62afe660f61c76/research/gilbreath-two-width-cutoff-one-erasure-two-bridges.md) identifies the prefix-query graph as two paths; reflection j↦N−j preserves each path and swaps its ends. If v=u+1, one path is the isolated fixed central prefix address. One may add any distinct interval.

Let k be the number of nonfixed prefix addresses (thus k is even), r be the number of paths containing a nonfixed address (1 or 2), and d=2e+s+1. The exact number of **additional** reports sufficient for every palindromic target is
```
0                       if d=1;
r+(d−2)k/2              if 2≤d≤k−1;
all missing edges       if d=k and there is a central fixed address;
impossible              beyond the maximum physical degree N.
```
In the complete-graph case the count is binom(N+1,2)−(N−1), since the initial graph has N−1 edges. This is the independent-register model with exact integer reports and arbitrary substitutions/erasures, not a claim about the prime tape meeting a height cap.

## Lower bound

A palindromic target has antisymmetric prefix charges under reflection, and any prescribed opposite pair of unit charges is such a target. The [charged-cut criterion](https://github.com/eliottcassidy2000/math/blob/46f3ba2855321a040c77b9bb361053bab8feb6f5/research/gilbreath-overlap-error-correcting-coefficient-cuts.md) therefore requires all nonfixed singleton degrees to be at least d. In the two-path graph their degree sum is 2k−2r: every nontrivial path has two nonfixed leaves, while its possible fixed point is interior. Each new edge can supply at most two degrees to these addresses. If d=k with a fixed address, a nonfixed address has exactly k available neighbors, so all edges incident to it are required. With only one fixed address this means the complete graph.

## Matching construction

On nonfixed addresses, temporarily suppress the fixed middle address if it lies on a path, replacing its two incident edges by one virtual edge. Ignore that address if it is isolated. Join the ends of the r paths to make one cycle on k addresses, using r new intervals. Add the usual circular Harary edges: join neighbors at cyclic distances up to floor(d/2) and, for odd d, add the antipodal matching. The resulting graph on the k addresses is d-edge-connected by the [Harary construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/). It has kd/2 edges and contains the cycle, so after closing that cycle the extra cost is (d−2)k/2. Undo the virtual edge by subdividing it through the original central address. Any cut separating two nonfixed addresses still crosses at least d edges; if the sides of the virtual edge are opposite, at least one of the two replacement edges crosses. All palindromic targets are therefore protected.

For widths **27 and 127**, N=151 and k=152, so one unknown wrong report (d=3) costs exactly **78 added intervals**, or 228 total. Two added intervals are enough only for a marked erasure, not an unmarked wrong report. This optimum preserves the initial fixed bank and is not an adaptive repair count or a prime-side bound.
