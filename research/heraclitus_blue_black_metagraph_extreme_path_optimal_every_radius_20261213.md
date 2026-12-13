# One blue/black walk gives the most balanced score spectrum at every radius

The [exact shortest walk to the balanced layer](https://github.com/eliottcassidy2000/math/blob/0dee06b84c470a709851f456c88864135502143a/research/heraclitus_blue_black_metagraph_exact_geodesic_to_balanced_peak_20261213.md) always uses an extreme-endpoint Hamilton path. It does more: **at every step budget it maximizes cyclic triangles over the entire literal blue/black ball**, and, after sorting, it yields a score vector majorized by all other attainable ones. Thus it minimizes every separable convex score statistic simultaneously. This concerns the two colors combined, not a prescribed color word.

## The independent queues of possible transfers

Work in the converse-merged metagraph. Choose labels coherently along a walk and change to the converse when necessary. Each line is then reversal of a directed Hamilton path, so in the labeled score animation it transfers one integer unit from the path's start to its end. In particular after at most t lines the final score vector x can be compared with the initial vector d so that
```
Σ_i max(d_i−x_i,0)=Σ_i max(x_i−d_i,0)=s≤t.
```
Converse and relabeling do not change cyclic triangles. For convex statistics not individually converse-invariant, this comparison and the majorization assertion use the labeled representative in this path-reversal convention.

For a convex function φ on the integer degree range, list all potential decrement marginal gains φ(u)−φ(u−1) for each coordinate beginning at its own d_i and running down, and all possible increment costs φ(v+1)−φ(v) for each coordinate beginning at d_i and running up. Within a coordinate the decrement gains are nonincreasing as it is depleted, while increment costs are nondecreasing as it is filled. Any terminal change with net mass s therefore has improvement in Σφ at most the sum of the s largest available decrement gains minus the sum of the s cheapest available increment costs. This relaxation even permits the two queues to overlap in their labels.

Now run the extreme-endpoint path reversal (available by Thomassen's theorem) up to its first balanced score vector. Every decrement is on a maximum, every increment on a minimum, and no vertex is used in both roles before stopping. To see this last point, in odd order all decrements start above the central score k and all increments start below it; both stop at k. In even order, while both outer excesses are positive, donors are above k and receivers below k−1. Once one excess clears, the still-missing transfers only fill receivers up to k or lower donors to k−1, never using a previous vertex in the opposite role. More directly, while unbalanced the maximum cannot be a previously increased vertex, nor the minimum a previously decreased one: in the one-sided regimes those previous changes ended on the opposite central score.

Accordingly the greedy choices really realize the independent queues: the current maximum is a largest undecremented score in the decrement queue (previous increments on other labels cannot suppress any candidate), and the current minimum is the analogous cheapest unfilled score. This is simultaneous for every convex φ since its marginal slopes are ordered by the score. Each paired gain is nonnegative by convexity. The greedy walk thus attains the relaxation for s=t until balanced, and beats the relaxation for every s<t. At greater radii the balanced score vector is already the majorization minimum among all integer scores of the prescribed total. Taking hinge functions φ(u)=max(u−λ,0) proves the majorization claim.

## Explicit upper envelope from the transitive node

Let t_j=j(j+1)/2 and 0≤j≤floor((n−1)/2). At the jth completed stage the maximum attainable cyclic-triangle count within that radius is
```
C_max(t_j)= n·j(j+1)/2 − j(j+1)(2j+1)/3.
```
For t_(j−1)≤t≤t_j the envelope is the linear interpolation on integer radii with slope n−2j. After the final stage it stays at the balanced maximum. This follows by summing the path's j gains of size n−2j, and is an upper bound on every competing path, including nonmonotone ones.

The bound is about an upper envelope, not every intermediate integer height in that ball. Moreover neither Hamiltonian path counts nor the geometry of same-score fibers follow from it. The [reachability-topology star](https://github.com/eliottcassidy2000/abstract-structures/blob/d4c1738bd34ee8b82e1e9d9a414fc521f8504432/marked-tournament-projection/reachability-star-and-cut-geodesics.md) still collapses the entire uphill suffix after its first move.
