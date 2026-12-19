# Exact compression of a long Chan–Pak return by singleton versus longer runs

In the [uniform two-orbit return template](https://github.com/eliottcassidy2000/math/blob/d4736ae898c8d8fb53831f40fbddcdf90acc2d82/research/chan-pak-first-eight-path-counts-two-moving-orbits.md), the two seven-orbits are A→B. The return w₁,…,wₛ has forward consecutive arrows and backward nonconsecutive arrows. B beats only w₁ among the return vertices, and only wₛ beats A. Splitting the return into runs gives an exact count at arbitrary length, not just a lower bound. It needs only to remember **which runs are singletons**.

In any full path divide the return vertices into maximal consecutive increasing runs of the form w_i,w_(i+1),…,w_j, without breaking an unbroken such string. These runs jointly form a composition of s in their original positional order, though they may occur in a different order in the full path. Index them from 1 through k by their original position, and mark each as short (one vertex) or long (at least two). In the compressed path:

* Between runs, any forward move is forbidden: if neighboring runs occur consecutively in the original order they should have merged, and a forward jump over a run has no arc.
* A backward move is allowed except between neighboring runs that are **both short**. Those two original vertices are consecutive and have only a forward arc.
* B can enter only run 1. A run can exit to B except run 1 when it is short.
* Only run k can exit to A. A can enter any run except run k when it is short.

These are the only constraints. An adjacent pair in the compressed traversal needs a real arc from the last vertex of its first run to the first vertex of its next run, not an arbitrary arc between runs. This is why the compressed object is a directed graph, possibly with arcs both ways at the shore–run interface, rather than a tournament. The constraints above follow directly from the first and last vertices of each run; conversely they guarantee a legal full path and the same maximal-run decomposition.

Let B(M) be the exact compressed count for a short/long mask M of length k. Compute it using the two-orbit run-weight DP without changing its recurrence, but with the directed adjacency above. A and B retain their original run weights; each compressed return label is visited once. If M has u short and v long positions, the number of compositions of s with that mask is
```
binom(s−u−v−1,v−1)   if v>0 and s≥u+2v,
1                    if v=0 and s=u,
0                    otherwise.
```
This is just stars and bars on the surplus lengths of the long positions. The exact count is the sum of these weights times B(M) over all masks of length at most s. The count depends on locations of the long positions, not merely on how many there are.

A useful generating-function form is therefore
```
Σ_(s≥1) H(T_s) z^s = Σ_(M nonempty) B(M) z^u (z²/(1−z))^v .
```
Every weight is nonnegative. Retaining only selected masks gives certified lower bounds, while summing all admissible masks detects increases missed by separating the return into prescribed increasing runs. This is an exact description of this uniform family, not a bound on all Chan–Pak counts.
