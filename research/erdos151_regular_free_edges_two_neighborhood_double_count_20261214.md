# A quadratic free-edge budget of asymptotic d²/4 for regular graphs

A safe set contains no ambient maximal clique of size at least two. A free edge lies in no triangle. This is a restricted theorem for Erdős #151: **a d-regular graph of order n≥floor(d²/2) has a safe extension of some open neighborhood under the following budget.** Put U=n−d−1 and c=d²−2n+2. If the graph has f free edges with
```
f < n−2d+1,
[2d(d+1)−2(c+2)] f − 4 f²/n < n[2U−(d−1)c],
```
then such a safe (d+1)-set exists. At the quadratic boundary this allows asymptotically d²/4 free edges, compared to d²/12 in the [one-neighborhood averaging bound](https://github.com/eliottcassidy2000/math/commit/84b5d5b421d6ccbf9bfd084247a74f42846c2681). For d,n=(8,32),(9,40),(10,50),(100,5000) the new bound allows 7,8,14,2377 free edges, respectively, without placement restrictions. The regularity assumption is essential to this proof, and the unrestricted problem remains open.

## Count all receiving links, including ones with free edges

Assume no neighborhood extends safely. At a vertex v let S=N(v), put F=G[S], and use U also for the number of vertices outside N[v]. Write t_v for the number of free edges at v; these are exactly the isolated sites of F. Call an exterior site exceptional if it sees S via a free edge, and let b_v count them. Every ordinary exterior site must see an edge of F, or it extends S safely: cliques inside S extend by v, and no new triangle or maximal edge can be contained otherwise. In particular at least two active sites are needed for each of the U−b_v ordinary visitors. Since every active site has at most d−2 exterior neighbors, 2(U−b_v)≤(d−t_v)(d−2). The first hypothesis f<n−2d+1=U−d+2 and b_v≤f therefore force d−t_v≥3.

Let Y_v=2|E(F)|−(d−t_v), the sum of degree excesses above one on nonisolated link sites. Let E_v denote the sum of k_w−2 for ordinary exterior sites and k_w for exceptional ones, where k_w counts their neighbors in S. Exact cross-incidence counting in a regular graph gives
```
E_v=c+t_v−Y_v+2b_v,   E_v≥b_v,   Y_v≤c+t_v+b_v.
```
A clean site is ordinary with k_w=2, so there are at least U−E_v clean sites.

For a clean site w at center v let a,z be its exactly two neighbors in S. They are adjacent. In the receiving link at a, the ordered wedge v–z–w is induced (v,w are nonadjacent); in the receiving link at z there is likewise the wedge v–a–w. These are two distinct charge records, and a charged ordered wedge at a recovers its original (v,w) unambiguously. This strengthens the [distinct-shadow bound](https://github.com/eliottcassidy2000/math/commit/5837acad64de977f59e1e7d0585547f3d8e87afc) by summing over **all** choices of v in one receiving link, not bounding that link separately for every v.

For a fixed receiving link at a, count all ordered wedges, even non-induced ones, to upper bound the charge. This is Σ_z deg(z)(deg(z)−1) with degrees taken in the link. Its active sites have degree at most d−t_a−1, so the count is at most (d−t_a−1)Y_a. Therefore
```
2 n U ≤ Σ_v [2E_v+(d−t_v−1)Y_v].
```
As d−t_v−3≥0, substitute the bound on Y_v after writing the summand as 2(c+t_v+2b_v)+(d−t_v−3)Y_v. The result is at most
```
(d−1)c + (d+1)(t_v+b_v) − (c+2)t_v − t_v(t_v+b_v).
```

## Average over the free-edge contacts

The sum of t_v is 2f. For each exceptional exterior occurrence at v choose a witnessing free edge xw with x in S and w exterior. Per free edge, each endpoint has d−1 neighbors other than the other endpoint, and none is a common neighbor. Thus Σ b_v≤2(d−1)f, making Σ(t_v+b_v)≤2df. Finally Σ t_v(t_v+b_v)≥Σ t_v²≥4f²/n. Substitution gives the reverse of the second strict hypothesis, a contradiction.

At n=floor(d²/2), c=2 or 3, U=n−d−1, and the right side scales as d² n while the coefficient of f is asymptotic to 2d². This gives threshold (1+o(1))d²/4. The numerical checks are substitutions in the two strict inequalities; they are not a graph census. Outside the regular class, the exact cross-incidence identity acquires the ambient degree deficits of S, and receiving-link wedge sums include only arrivals from maximum-degree centers; neither is silently discarded.
