# Erdős #151: a matching of free edges doubles the useful budget

A free edge lies in no triangle; a safe set contains no ambient maximal clique of size at least two. Suppose the free edges form a matching of size at most f, with f≥4. If maximum degree d≥f+4 and n≥floor(d²/2), then some maximum-degree open neighborhood extends by one vertex to a safe set of size d+1. In particular at n=40,d=9 a matching of **five** free edges is allowed, even if they meet maximum-degree vertices. This is a structured subcase of [Erdős #151](https://www.erdosproblems.com/latex/151), not a solution of the unrestricted conjecture. It uses the [clean-shadow idea](https://github.com/eliottcassidy2000/math/commit/5837acad64de977f59e1e7d0585547f3d8e87afc) with the stronger ledger forced by the matching.

Write S=N(v), U=V\(S∪{v}), F=G[S] for a degree-d center, and assume no safe one-site extension anywhere. Every ordinary site w∈U (one with no free edge into S) must see a link edge in S. A clean site is ordinary and has exactly two neighbors in S. Write ε=d mod 2.

## If no full-degree vertex meets a free edge

For every center all S sites have link-degree at least one. Let b count exceptional exterior sites; they use b distinct free endpoints inside S, all deficient. Thus the deficit D=Σ_(a∈S)(d−deg(a)) is at least b. The exterior surplus E counts d_S(w)−2 at ordinary sites and d_S(w) at exceptional sites, so E≥b. The link excess X=2|E(F)|−d satisfies
    D+E+X≤2+ε+2b.
In particular X≤K=2+ε uniformly over all degree-d sites, D+E≤2+2f, and D≤f+2.

Each clean site adjacent to a full-degree a∈S is a distinct distance-two vertex from v in G[N(a)], via the other endpoint of its clean link edge. There are at most X_a≤K such vertices per a: each is reached by an edge away from a neighbor of v, and the sum of the excess degrees of those neighbors is at most the link excess. A deficient site of S has at most d−3 exterior neighbors. There are at most D deficient sites and at least |U|−E clean ones. Hence
    2|U| ≤ dK + (d−3−K)D + 2E
          ≤ d(K+f+2)−K(f+2)−f−6,
using d−3−K≥2. This is strictly below d²−2d−2−ε ≤2|U|. To see strictness, subtract the upper bound; the resulting quadratic increases for d≥f+4, and at d=f+4 it is f in even parity or f−3 in odd parity. Both are positive on their allowed cases.

## If a full-degree vertex meets a free edge

Choose v on its unique free edge vx. Its only isolated link site is x. Any ordinary exterior site needs two neighbors among the d−1 nonisolated sites; any exceptional site has a free neighbor among those sites as well, since no other free edge touches x. Thus the incidences from nonisolated S sites into U satisfy
    2|U|−b ≤ incidences ≤ (d−1)(d−2).
Since b≤f−1, the lower minus upper bound is at least d−f−3−ε. At d≥f+4 this is positive except possibly at equality d=f+4 odd. In that case b=f−1, the nonisolated sites all have degree d and form an induced matching in F, and every ordinary exterior site sees exactly the two endpoints of a matching edge. Each exceptional exterior site sees exactly one nonisolated site, its free partner. All free edges are now accounted for.

Choose an unmarked nonisolated site c (at most f−1 of the d−1 sites are marked). Let a be its link mate. The site c has full degree and meets no free edge. Its neighborhood consists of v,a and ordinary exterior sites which all see a. Thus a is universal inside G[N(c)], and the excess there is at least d−2. However the only possible free edges across this new link are vx and the single edge at a if a is marked: every other free endpoint lies outside N(c). Thus b_c≤2 and the elementary incidence ledger gives X_c≤2+ε+b_c≤5, contradicting d−2≥7. This also rules out the equality case.

The condition is a matching on the actual free edges, not independence of all endpoints in the ambient graph. No assumption on clique number is used.
