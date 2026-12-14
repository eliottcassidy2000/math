# Nonregular double-shadow certificate for Erdős #151

Write C for the set of degree-d vertices in an arbitrary graph of maximum degree d, U=n−d−1 and c=d²−2n+2. As usual, safe means avoiding every ambient maximal clique of size at least two, and free edges are edges in no triangle. The [regular double-receiving count](https://github.com/eliottcassidy2000/math/commit/9527279be8d3f4d5702311138565bdada3882d65) extends to a degree-deficient setting, with a correction that can **improve** the certificate.

## Explicit corollary

Suppose no free edge touches a member of C. For a vertex x write d_C(x)=|N(x)∩C|. Put
```
L = Σ over free edges xy [d_C(x)+d_C(y)],
D = Σ over v∈C Σ over a∈N(v) (d−deg(a)).
```
Then a degree-d open neighborhood extends safely whenever
```
(d+1)L − 2D < |C|[2U−(d−1)c].
```
For example at n=50,d=10, at least forty maximum-degree vertices and at most twelve free edges avoiding those centers suffice, without any matching assumption. Here U=39, c=2, L≤18·12, and 11·18·12=2376<40·60. This is a restricted #151 result, not a claim for arbitrary placements when a free endpoint itself has full degree.

## Refined certificate, including incident free edges

Assume no center extends. For v∈C use S=N(v), F=G[S], and define t_v as the count of free edges incident with v (the isolated link sites), b_v as the count of exceptional exterior sites seeing a free edge into S, Δ_v as the sum of ambient degree deficits in S, and Y_v as the degree excess above one on the active (nonisolated) sites of F. Write E_v for ordinary exterior S-degree surplus above two plus full exceptional S-degrees. Every ordinary exterior site must see a link edge. The exact count is
```
Δ_v+E_v+Y_v=c+t_v+2b_v,      E_v≥b_v.
```

A clean ordinary site with precisely two S-neighbors a,z sends one ordered induced wedge v–z–w into the link at a and similarly v–a–w into the link at z. It sends two in all. When the receiving center is in C, these wedge records are injective (the first and last vertices are the original center and outside witness). To cap the losses at submaximal receivers, for each v define
```
Λ_v = Σ over deficient active a∈S [deg(a)−1−deg_F(a)].
```
This is their total exterior degree, an upper bound on the number of clean charges sent to them. Inactive sites receive no such charge since they cannot be an endpoint of the witnessing link edge. A deficient active site with deficit δ≥1 contributes at most d−2−δ≤(d−3)δ, for d≥3. Put Q_v=(d−3)Δ_v−Λ_v≥0.

For full-degree receivers, only wedges whose first endpoint is in C count. If ℓ_z=deg_F(z), m_z=|N_F(z)∩C| and a_v=d−t_v is the active-site count, define
```
R_v = Σ over active z [(a_v−1)−m_z](ℓ_z−1)
      + 2 Σ over triangles T in F |T∩C|.
```
The ordered induced wedges with first endpoint in C total precisely (a_v−1)Y_v−R_v: first count all ordered wedges with eligible first endpoint, then subtract the triangles (two centered wedges per eligible first vertex). Hence R_v≥0. Globally,
```
2|C|U ≤ Σ over v∈C [2E_v + Λ_v + (a_v−1)Y_v − R_v].
```
This inequality is valid even if a_v<3. When all a_v≥3, maximize in Y_v using Y_v≤c+t_v+b_v−Δ_v. The resulting necessary condition is
```
2|C|U ≤ Σ_v [
 (d−1)c + (d+1)(t_v+b_v) − (c+2)t_v − t_v(t_v+b_v)
 + (t_v−2)Δ_v − Q_v − R_v
].
```
Thus deficiencies give a bonus whenever t_v≤1, are neutral in this coarse Δ term at t_v=2, and otherwise must be accounted for. The additional Q_v and R_v corrections never increase the bound. In particular for t_v=0 we have a_v=d, and summing b_v gives at most L: for a free edge xy, the eligible centers witnessing an exterior contact through x are exactly the full-degree neighbors of x, and similarly for y. A center adjacent to one endpoint is not adjacent to the other since a free edge has no common neighbor. Counting distinct exceptional sites can only reduce this weighted sum. Dropping Q_v,R_v proves the corollary.

The [local exposure result](https://github.com/eliottcassidy2000/math/commit/6f361b5155e6fc3333876e813d178c33aca74039) retains both marked vertex labels and degree deficits. The [regular wedge count](https://github.com/eliottcassidy2000/math/commit/9527279be8d3f4d5702311138565bdada3882d65) uses both endpoints of each witness. The [marked Schur survivor test](https://github.com/eliottcassidy2000/math/commit/3449e7d7b08d5f7409107020db13836493f57a7a) is another example where filtering the allowable receivers before counting can sharpen a coarse global constraint.
