# Erdős #151: one more matched free edge at every even degree

Let d≥8 and n≥floor(d²/2). For each degree-d vertex v, form the **visible free-edge set**: the free edges incident with v, together with the free edges between N(v) and the exterior of N[v]. Suppose each visible set is a matching. There is no condition on the total number of free edges, nor on how visible sets at different centers intersect. If each visible set has size at most
```
d−3  for even d,
d−4  for odd d,
```
then some maximum-degree open neighborhood extends to a safe d+1 vertices. Thus at n=32,d=8 it suffices to allow five visible matched edges; this includes the case of five free edges in a matching globally. The result extends the [degree-minus-four bound](https://github.com/eliottcassidy2000/math/commit/ad071031d947f1db4f9d9c0dc56e205ab3c62693) and the [local-exposure formulation](https://github.com/eliottcassidy2000/math/commit/6f361b5155e6fc3333876e813d178c33aca74039). Unrestricted Erdős #151 remains open.

Suppose no degree-d center has a safe extension. For a center v use S=N(v), U exterior to N[v], F=G[S]. An exterior site is exceptional when a free edge joins it to S. Each other site must see an edge of F, since each edge to S lies in some triangle and all cliques wholly in S extend by v.

## If a free edge touches a full-degree center

Let vx be that edge, necessarily unique at v. The isolated link site x cannot send a free edge to U under the visible matching hypothesis. Set L=S minus {x}, and let b count exceptional exterior sites. All ordinary sites need two neighbors in L; exceptional sites need one. Every member of L has at most d−2 exterior contacts. Therefore
```
2|U|−b ≤ (d−1)(d−2).
```
For even d the hypothesis is b≤d−4. At the quadratic order the lower bound on the left is already (d−1)(d−2), so only equality is possible. That would make the d−1 members of L each have link degree one, which is impossible for odd d−1. This parity contradiction buys the extra edge.

For odd d the hypothesis b≤d−5 likewise forces equality. Thus L is a matching of full-degree sites. Each ordinary exterior vertex sees exactly one full matching pair in L; each exceptional exterior site has exactly its free-edge endpoint as a neighbor in L. These marked endpoints are distinct. At each matching edge the two ends have the same ordinary exterior contacts and are full degree, so either both or neither are marked. There are four unmarked sites. Pick one unmarked pair a,c; they are true twins, with common exterior set W. If W had an edge ww', then S plus w would be safe: its only triangle through w is acw and extends by w', and there is no free contact through w. Thus W is independent. The link at a is consequently a star centered at c, with leaves v and W. Any ordinary site outside N[a] misses c by twin equality and extends safely. Such a site exists because the local visible bound at a is ≤d−4, whereas the exterior has more vertices. This rules out every incident free edge at a full-degree center, without counting unseen free edges.

## If no free edge touches a full-degree center

Use the [active-leaf transfer](https://github.com/eliottcassidy2000/math/commit/d36282080415c72a6f6af040b521835413d85f30). Let b be the number of exceptional sites, Δ the ambient degree deficit of S relative to d, E the sum of ordinary contact surplus above two and full exceptional contact counts, and X=2e(F)−d the link excess. Counting gives
```
Δ+E+X ≤ 2+(d mod 2)+2b.
```
The local matching gives exactly b free crossing incidences and b different link endpoints, all deficient. Thus Δ≥b, E≥b and E−b≤2, since X≥d mod 2.

Call an exterior site clean if ordinary with exactly two link neighbors. Direct an arrow v→a to each full-degree link leaf a with a clean witness. Every full-degree link leaf has d−2 exterior contacts, and at most E−b of these are not clean: dirty ordinary sites spend surplus and exceptional contacts to a are not free, because a has full degree. Hence all such leaves send an arrow. Each arrow becomes a distinct full-degree active leaf in the receiving link: the old center has exactly one neighbor there, which also sees the clean witness. Conversely a full-degree active leaf in any link has more exterior neighbors than its own link neighbor and yields an incidence at an exterior site missing the latter. Charge that incidence to ordinary surplus or exceptional **nonfree** contacts, in both cases outside the b free incidences. Distinct leaves charge distinct incidences; an ordinary witness edge at such a site cannot contain the charged leaf. Thus indegree is at most E−b.

The number of nonleaves is at most X and the number of deficient sites at most Δ. At every center, outdegree minus indegree is therefore at least
```
d−X−Δ−(E−b) ≥ d−2−(d mod 2)−b ≥ 1.
```
This is impossible in a finite directed graph. The proof only uses the visible matching at each center and the explicitly stated parity-dependent size bound.

The useful dictionary combines [local mark counts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/erdos-151/local-free-exposure-clean-shadows.md) with the [marked-link path atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/7afad77ef2a9f563015f063e532c541e9086f8d9). As in the [forced trimer boundary check](https://github.com/eliottcassidy2000/math/commit/2402fabd5c222df036a48c1f3eea0f89a5d6cce7), equality of an incidence count is not yet a certificate: here parity rules out the apparent equality case.
