# Erdős #151: a degree-minus-four allowance when free edges are disjoint

Suppose G has maximum degree d≥8 and n≥floor(d²/2). If its triangle-free edges form a matching of size at most d−4, then some degree-d open neighborhood extends by one nonneighbor to a safe set (a set containing no ambient-maximal clique of size at least two). In particular at n=40,d=9 this allows **five** disjoint free edges. The [arbitrary-placement budget](https://github.com/eliottcassidy2000/math/commit/5837acad64de977f59e1e7d0585547f3d8e87afc) guarantees three there but does not require them to be disjoint.

Use the notation and the distinct distance-two charge from [the clean-shadow proof](https://github.com/eliottcassidy2000/math/commit/5837acad64de977f59e1e7d0585547f3d8e87afc). Put c=2+(d mod 2). Assume no degree-d neighborhood extends safely.

## No maximum-degree vertex meets a free edge

At any degree-d v, denote by b the exceptional exterior count, q the number of distinct endpoints in its link of free edges crossing the boundary, Δ the link's ambient degree deficiency, E the exterior surplus, and X the link degree excess. Because free edges are disjoint, b=q. All q endpoints have deficient degree, so Δ≥b and E≥b. Thus X≤c+2b−Δ−E≤c. Each high-degree site in the link at v supplies at most c clean-shadow incidences by the neighboring-link argument. A deficient site can supply at most d−3. Consequently
```
2|U| ≤ dc+(d−3−c)Δ+2E.
```
Use Δ+E≤2+2b, E≥b, and d−3−c≥2 (true for d≥8). Then
```
2|U| ≤ dc+2(d−3−c)+(d−1−c)b
      ≤ dc+2(d−3−c)+(d−1−c)(d−4).
```
For even d this is d²−3d+2, below 2|U|≥d²−2d−2 by d−4. For odd d it is d²−3d+4, below 2|U|≥d²−2d−3 by d−7.

## A maximum-degree vertex meets a free edge

Choose such a v. Its unique incident free edge is vx, and x is the only isolated site in the link. Any exceptional exterior site must meet a nonisolated link site (x already uses its one free edge), while ordinary exterior sites require at least two nonisolated link neighbors. Hence 2|U|−b≤(d−1)(d−2), and b≤f−1≤d−5. The lower bound on 2|U| makes this impossible for even d. For odd d, all of these bounds must be equalities.

At equality F−x is a perfect matching of high-degree sites; each ordinary exterior site sees exactly the two endpoints of one matching edge among the nonisolated sites. Each exceptional exterior site sees exactly one nonisolated site, its marked free-edge endpoint. There are exactly d−5 marked nonisolated sites, all distinct. For each matching edge a–z, its two endpoints have the same ambient degree d and the same ordinary exterior neighbors and so either both are marked or neither is marked. There are four unmarked sites. Pick an unmarked matching edge a–z. Its endpoints are true twins, so the link at a has a universal vertex z and link degree excess at least d−2. But a itself has no free edge, and its link contains no free-edge endpoint except v. (All free edges have already been accounted for in the equality case.) Therefore b_a=1, and the incidence budget gives X_a≤c+b_a=4. Contradiction for odd d≥9.

The local placement condition matters: this treats disjoint free edges, not arbitrary sets of d−4 free edges, and does not settle unrestricted Erdős #151.
