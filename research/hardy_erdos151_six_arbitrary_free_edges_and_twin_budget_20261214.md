# Erdős #151: six arbitrary free edges at order forty

Call an edge free if it lies in no triangle. A vertex set is safe if it contains no ambient-maximal clique of size at least two.

**Theorem.** At maximum degree nine and order at least forty, **six free edges in arbitrary placement** still permit a safe ten-set obtained by adding one vertex to a maximum-degree neighborhood. More generally, with at most k free edges, **d≥k+4**, d≥8 and n≥floor(d²/2) suffice for a safe one-vertex extension. The order-forty six-edge statement is not covered by d≥k+4.

The [separate six-edge proof for unmarked centers](https://github.com/eliottcassidy2000/math/commit/14fa701cbb8a5adb8fda2fbb781bf325d235b41e) handles the order-forty case when none of the free edges touches a degree-nine vertex. The [active-leaf receiving argument](https://github.com/eliottcassidy2000/math/commit/d36282080415c72a6f6af040b521835413d85f30) covers no-touch d≥k+4. Below we settle the complementary case by counting every tree in a link, not classifying its shapes.

Assume no maximum-degree neighborhood extends safely. Pick a degree-d vertex v incident to t≥1 free edges, put S=N(v), and let U be the exterior of S∪{v}. A vertex in U is exceptional if it meets S by a free edge. Every ordinary exterior vertex must see a link edge, since otherwise adding it to S is safe. Put b equal to the number of exceptional exterior vertices and c=2+(d mod 2); thus 2|U|≥d²−2d−c.

## A link tree either pays two units or supplies twins

The nonisolated part of the link has d−t sites. It provides at most (d−t)(d−2) exterior contacts; ordinary vertices demand at least 2(|U|−(k−t)). If t≥2, the demand minus supply is at least 2d−2k−c>0 in both claimed ranges. Hence t=1. Write x for the sole isolated link site, L=S∖{x}, and X_L=2e(G[L])−|L|, Δ_L=Σ_(u∈L)(d−deg(u)). Let E_L count, into L, ordinary contacts above two and all exceptional contacts. The exact budget is
```
X_L+Δ_L+E_L ≤ c+2−d+2b ≤ c+2k−d.
```
The final bound is strictly less than |L|=d−1: at (d,k)=(9,6) it is six; for d≥k+4 it is at most d+c−8.

Suppose L has no isolated edge whose two endpoints are full-degree true twins. Any isolated edge az spends at least two units of Δ_L+E_L. Indeed, if its endpoints have w common exterior neighbors then their total deficiency plus their private contacts is 2(d−2−w). This vanishes exactly for full-degree twins. Each private contact must use surplus: if ordinary it is outside that exterior vertex's witnessing link edge, since z is the only link neighbor of a and is absent at that contact; if exceptional every contact is charged.

Each nontrivial tree component in L also spends at least two units: select two of its leaves, which both have nonleaf parents. For each selected leaf use a unit of its deficiency if it is deficient. Otherwise its d−2 exterior contacts exceed its parent's at-most-(d−3) contacts, so some contact misses its parent and spends a surplus incidence. Distinct leaves consume distinct incidences or deficiencies, none already used by isolated-edge components. If T is the number of tree components, these charges give Δ_L+E_L≥2T. The degree-excess identity gives X_L≥|L|−2T because each other component has at least as many edges as vertices. Thus X_L+Δ_L+E_L≥|L|, contradiction.

## Switch to the surviving twins

Let a and z be the full-degree true twins. Neither meets a free edge. The link of a has z as a universal vertex, so its excess X_a is at least d−2. Choose one original crossing free edge for each of the b distinct old exceptional exterior vertices. A selected edge can cross the new neighborhood boundary only if its old exterior endpoint sees both twins: the only site of L in the new link is z, which is not a free-edge endpoint. Distinct selected edges therefore spend two distinct old L contacts each. Allow also the old edge vx and every one of the k−1−b unselected edges. The exceptional count b_a at a satisfies
```
b_a ≤ 1+floor(E_L/2)+(k−1−b)
    ≤ k+floor((c+2−d)/2).
```
Here X_L≥0 was used. The basic cross-incidence budget at a yields X_a≤c+b_a: its link has no isolates, and exceptional vertices account for at least b_a units of surplus. For (d,k)=(9,6) this gives X_a≤7=d−2. For d≥k+4,d≥8 it also gives X_a≤d−2 (use k≤d−4 and floor((c+2−d)/2)≤−2 for even d or for odd d≥9).

Hence the link of a is exactly a star centered at z. No exterior vertex of a can see z, since a and z are twins. There is an ordinary exterior vertex (|U_a|≥floor(d²/2)−d−1 is greater than k in the stated ranges), and it cannot see a link edge. This is the required contradiction.

The result is restricted to a bounded number of free edges at the quadratic order threshold; it does not settle unrestricted Erdős #151.
