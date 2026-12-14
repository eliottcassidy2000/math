# Erdős #151 at the regular quadratic boundary: six free edges at (40,9)

The [local exposure theorem](https://github.com/eliottcassidy2000/math/commit/6f361b5155e6fc3333876e813d178c33aca74039) uses clean exterior vertices to transfer a charge between links, and the [averaged free-contact theorem](https://github.com/eliottcassidy2000/math/commit/84b5d5b421d6ccbf9bfd084247a74f42846c2681) avoids assuming a uniform local budget. Here regularity lets the clean-shadow count itself be summed over all receiving links. It works even if free edges touch every center.

**Theorem.** Let G be d-regular on n vertices, with d≥6, n≥floor(d²/2), and f edges in no triangle. Put u=n−d−1, δ=d mod 2, and K=n−floor(d²/2). If
```
2d(d+3) f < n [2u − d(2+δ−2K)],
```
some open neighborhood extends to a set of size d+1 containing no ambient maximal clique of size at least two. There is no placement restriction on the free edges. At the quadratic boundary this permits:
```
(n,d)       maximum f allowed by this inequality
(40,9)      6
(50,10)     11
(5000,100)  2329
```
The allowed scale is asymptotically d²/4. These are regular-graph cases, not arbitrary maximum degree and not the unrestricted [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151).

## Count senders and receivers

Assume there is no safe open-neighborhood extension. For each v use S=N(v), U=V minus N[v], and let F_v=G[S]. Let j_v count incident free edges (the isolated vertices in F_v), and take
```
X_v = Σ_(a nonisolated in F_v) (deg_Fv(a)−1) = 2e(F_v)−d+j_v.
```
An exterior site is exceptional if it meets S by a free edge. Let b_v count the exceptional sites. An ordinary exterior site must see an edge of F_v, by the safe-extension criterion. Let E_v count its S-degree minus two if ordinary and its whole S-degree if exceptional, summed over exterior sites. By regularity, the number of S–U incidences is exactly d(d−2)+j_v−X_v. Counting from U gives
```
X_v + E_v = 2+δ−2K + j_v + 2b_v.
```
In particular E_v≥b_v.

There are at least u−E_v ordinary exterior vertices with exactly two contacts in S. Each of them w has two contacts a,c, an edge of F_v. Charge this clean witness to both receiving links F_a,F_c. For a fixed ordered pair (v,a) with a∈N(v), all such w inject into edges cw of F_a leaving some c∈N_(F_a)(v) other than cv. Indeed v,w are nonadjacent in the original graph, c is a neighbor of v within F_a, and w lies at distance two from v in that link. A receiving edge identifies w as its endpoint outside N[v], so the injection does not count one edge twice. The number received is at most
```
Σ_(c∈N_(F_a)(v)) (deg_Fa(c)−1) ≤ X_a.
```
The sum only uses nonisolated sites, so no hypothesis about the absence of free edges at a is needed. Sum over v and a. Each a has exactly d sending neighbors:
```
2nu ≤ d Σ_v X_v + 2 Σ_v E_v.
```

## One shared global budget

Using the incidence identity and E_v≥b_v, bound the right side by
```
dn(2+δ−2K) + d Σ_v j_v + (d+2)Σ_v b_v.
```
Here Σj_v=2f. Also Σb_v≤2df: for each free edge xy, at most the d neighbors of x can see y as an exceptional exterior site, and conversely for y. These neighborhoods do not overlap since xy lies in no triangle. This gives
```
2nu ≤ dn(2+δ−2K) + 2d(d+3)f,
```
the desired contradiction.

One can retain the exact Σb_v instead of 2df if several free edges repeatedly expose the same exterior vertex. This is the [sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) distinction in a two-link form: a clean witness is reconciled with the receiver's own surplus, whereas repeated free-edge sightings at a single site are paid only once.
