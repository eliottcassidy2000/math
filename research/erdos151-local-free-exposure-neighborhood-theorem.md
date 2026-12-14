# Erdős #151: a near-half-degree budget on local free exposure, not global free edges

An edge is free if it belongs to no triangle. A set is safe if it contains no ambient maximal clique of size at least two. For each maximum-degree vertex v let j(v) be the number of free edges incident with v. Let b(v) count distinct vertices outside N[v] having a free edge into N(v). Define local exposure L=max_(deg(v)=d)(j(v)+b(v)).

**Theorem.** If d≥10, n≥floor(d²/2), and L≤floor((d−2)/2), some maximum-degree neighborhood has a safe one-vertex extension. No bound on the total number of free edges is needed. This localizes the [global free-budget clean-shadow theorem](https://github.com/eliottcassidy2000/math/commit/5837acad64de977f59e1e7d0585547f3d8e87afc) at all d≥10. It does not resolve unrestricted [Erdős #151](https://www.erdosproblems.com/latex/151).

Put B=floor((d−2)/2), and assume no safe extension of any maximum-degree link. For each such center v, put S=N(v), U=V minus N[v], and write F for its link. An exterior vertex is exceptional if counted in b(v). Any other exterior vertex must see an edge of F: otherwise its addition produces no new maximal clique because its contacts to S are not free. Every clique entirely in S extends by v.

## Incident free edges, including equality

Suppose j=j(v)>0. The j incident free-edge endpoints are precisely the isolated link sites. All other sites send at most (d−j)(d−2) contacts to U. At least 2(|U|−b) such contacts are needed. For ε=d mod 2 and c=2+ε, the lower bound minus the upper is at least j(d−2)−c−2b ≥ jd−c−2B. The only nonpositive case at the allowed degrees is equality with j=1, d=2B+3 and b=B−1.

All d−1 nonisolated sites then have link degree one and ambient degree d. They form a matching. Each ordinary exterior vertex sees the two ends of exactly one matching edge, among the nonisolated sites, and each exceptional exterior vertex sees none of those sites. Consequently each matching pair a,c consists of true twins, with common exterior set W. Even if w∈W also sees the isolated site, its only triangle with the link is the one on a,c,w. If W had an edge ww', adding w to S would be safe: this triangle extends by w', and w has no free contact into S. Hence W is independent. The degree-d link N(a) is a star centered at c: it has leaves v and W, and v is adjacent to no exterior vertex. Any ordinary vertex outside N[a] misses c by twin equality, so gives a safe extension. Such a vertex exists because |V minus N[a]|>B≥b(a). Thus we may assume that no maximum-degree vertex meets a free edge.

## No incident free edges: localized clean-shadow count

For any maximum-degree center v let Δ=sum_(a∈S)(d−deg(a)), let X=2e(F)−d≥ε, and let E count full S-contact degrees at exceptional exterior sites and excess above two at ordinary exterior sites. Counting S–U incidences gives Δ+E+X≤c+2b. Hence Δ+E≤2+2B and Δ≤2+B. If b>0, some free endpoint in S is degree-deficient and E≥b, so X≤c+b−1≤B+2. If b=0 the same uniform cap follows from X≤c.

Call an exterior vertex clean if ordinary and its S-degree is two. There are at least |U|−E clean vertices. A full-degree site a in S has at most X_a clean neighbors. In its link each clean neighbor w lies at distance two from v, via its other S-neighbor z; the distinct vertices w can be charged to distinct edges leaving such z other than zv, at total cost at most the sum of link degree minus one, namely X_a. This works because the link at a has minimum degree one, as no free edge touches a. Each deficient site has at most d−3 exterior contacts. With K=B+2 and at most Δ deficient sites, we obtain
```
2|U| ≤ dK + (d−3−K)Δ + 2E.
```
For d≥B+7 this is at most 2d(B+2)−B²−5B−10. It is strictly smaller than d²−2d−3≤2|U|: at d=2B+2 the difference is B²−3B−1>0 for B≥4, and increases with d. The only remaining case here is d=10,B=4. The even parity improves K to c+B−1=5 (also valid when b=0), giving at most 50+2(Δ+E)≤70<78≤2|U|. This completes the argument.

## Why the local parameter can be much smaller

For arbitrarily large d, take K_d, attach a single degree-two connector at one core vertex, and beyond it arrange a chain of copies of K_(d−2,d−2), with one bridge between successive blocks and distinct bridge endpoints. Choose enough blocks to use a fixed positive fraction of floor(d²/2), and if needed pad to that order with a path attached at the far end. Off the clique all degrees are at most d−1; the clique attachment vertex is the unique maximum-degree vertex. It has j=b=1, so L=2, but the total number of free edges is of order d³. This example merely shows the scale difference in hypotheses; it is not an extremizer.

The parameter uses the union of distinct exterior exposures, not just the number of crossing edges. This is the same distinction used in the [local size-surcharge ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/2f4beec407969e72aab47da81f121eae14c7c45d), the [two-edge shared budget](https://github.com/eliottcassidy2000/math/commit/93067f8c2c78955bd1ebfdd6592b85f3f5fdaa12), and the [marked survivor test](https://github.com/eliottcassidy2000/math/commit/3449e7d7b08d5f7409107020db13836493f57a7a): what can spoil a local witness is measured by the affected labels, not by the total number of edges or marks elsewhere.
