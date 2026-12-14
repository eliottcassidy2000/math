# Clean shadows: Erdős #151 with a linear budget of free edges

A vertex set is **safe** if it contains no ambient-maximal clique of size at least two. An edge is **free** if it lies in no triangle. Let G have maximum degree d and n≥floor(d²/2) vertices.

**Theorem.** If f≥3, G has at most f free edges, and d≥2f+2, then some degree-d open neighborhood extends by one nonneighbor to a safe set. In particular at n=40,d=9 the safe ten-set conclusion survives **three** free edges, with no endpoint restriction. The [two-free-edge theorem](https://github.com/eliottcassidy2000/math/commit/93067f8c2c78955bd1ebfdd6592b85f3f5fdaa12) is stronger at low degree for its own budget. This is not the unrestricted [Erdős–Gallai problem](https://www.erdosproblems.com/latex/151).

The new move is to charge *distinct distance-two vertices in the neighboring link* rather than classify all shapes of deficient links. This extends the [two-edge local-budget proof](https://github.com/eliottcassidy2000/math/commit/a511ca198716e137223b9290c311b2ac201cff05) past the point where a single residual path describes all exceptional links.

## Setup and the neighboring-link charge

Assume no degree-d neighborhood has a safe extension. For any vertex v of degree d, put S=N(v), U=V∖(S∪{v}), F=G[S], and k_w=|N(w)∩S|. Call w∈U exceptional if it sees S via a free edge, ordinary otherwise. Each ordinary w must see a link edge (two adjacent sites of S), because otherwise the only newly contained cliques have size two and none is maximal. A **clean** w is ordinary and has k_w=2.

Suppose v itself meets no free edge, so F has minimum degree one. Let b be the number of exceptional w, Δ=Σ_(a∈S)(d−deg(a)), E=Σ_(w ordinary)(k_w−2)+Σ_(w exceptional)k_w, and X=2|E(F)|−d. Write ε=d mod 2 and c=2+ε. From the cross-incidence count,
```
Δ+E+X ≤ c+2b,     X≥ε,     E≥b,     0≤b≤f.
```
In particular Δ+E≤2+2b and Δ≤2+f. Also there are at least |U|−E clean vertices, since every non-clean vertex consumes one unit of E.

For a fixed degree-d site a∈S, provided a also meets no free edge, the number of clean w adjacent to a is at most **X_a**, the excess 2|E(G[N(a)])|−d in the link at a. Indeed, each w gives the induced path v–z–w inside that link, where z is its other S-neighbor. For fixed v in that link every distinct w at distance two can be charged to an edge leaving a neighbor z of v other than the edge zv, at total cost at most Σ_(z∈N_(G[N(a)])(v))(deg_(G[N(a)])(z)−1) ≤ X_a. This bound needs neither a path-shape hypothesis nor uniqueness of the middle vertex for other distance-two points.

## If a maximum-degree vertex touches a free edge

Use such a v and let f₀≥1 be its incident free-edge count. Its link has f₀ isolated sites, and each other site sends at most d−2 edges into U. At most f−f₀ exterior vertices are exceptional. No extension would imply 2(|U|−f+f₀)≤(d−f₀)(d−2), so 0≥f₀d−2f−c. At the claimed d≥2f+2 this can hold only at equality, with f₀=1 and d=2f+c.

At equality all d−1 nonisolated link sites have link-degree one and ambient-degree d, so d is odd. They form a matching. Let x be the isolated site. Every ordinary exterior vertex has exactly two neighbors among the nonisolated sites, and these form one matching edge. Every exceptional exterior vertex has no nonisolated S-neighbor, so all other free edges cross from x to the exceptional vertices. Hence each matching pair consists of true twins, and neither member meets a free edge. For either member a, its mate is universal inside G[N(a)], so |E(G[N(a)])|≥d−1. But the link budget at a gives 2|E(G[N(a)])|−d ≤ c+b_a≤3+f. This contradicts d−2=2f+1>f+3 for f≥3. (At even d equality was already impossible.)

## When all free edges miss all maximum-degree vertices

Now the link budget holds at every degree-d vertex. If b_a>0, at least one site in its link is an endpoint of a free edge and thus degree deficient. Hence X_a≤c+f−1≤f+2; if b_a=0 then X_a≤c and the same global bound holds. A deficient site has at most d−3 neighbors in U because it also sees v and at least one site of F.

Whenever all max-degree sites obey X_a≤K and d−3≥K, the clean incidences therefore give
```
2|U| ≤ dK + (d−3−K)Δ + 2E.
```

For f≥4 and d≥f+7 take K=f+2. Using Δ+E≤2+2f, Δ≤2+f, the right hand side is at most 2d(f+2)−f²−5f−10. This is strictly less than d²−2d−3≤2|U| for d≥2f+2: the difference at d=2f+2 is f²−3f−1>0 and increases with d. The only allowed remaining pair with f≥4 is f=4,d=10. Here parity gives K=c+f−1=5, so the bound is at most 50+2(Δ+E)≤70<78≤2|U|.

If f=3,d≥10 use K=5 and the same calculation, which gives an upper bound 10d−34<d²−2d−3. It remains to treat d=8,9. When the free edges are not exactly a three-edge star, X_a≤c+1 for every max-degree a: b_a=3 requires three distinct exterior endpoints and at least two marked link endpoints, hence Δ_a≥2; b_a≤2 gives the same bound directly. With K=c+1 we get 2|U|≤d(c+1)+2(Δ+E)≤d(c+1)+16, less than 46 or 60 respectively.

Finally suppose the free edges are a three-edge star centered at x. Use K=c+2. At either d=8 or d=9, d−3−K=1. The incidence bound forces b=3 (with b≤2 its right hand side is at most dK+12). Thus x∈S and Δ≥1. Writing X'=X−ε≥0, the bound is now 2|U|≤dK+16−Δ−2X'. Since 2|U|≥46 for d=8 or 60 for d=9, it forces X'=0 (X' is even), and Δ≤2. The link is a matching or a matching with one three-vertex path, respectively; in either case max link degree is at most two. A degree-d site a can attain X_a=K only when the star center x belongs to N(a), since equality requires b_a=3, one marked endpoint, and three different exterior endpoints. There are at most two such sites among S. The clean-incidence bound thus improves to 2|U|≤d(K−1)+2+2Δ+2E≤d(K−1)+18. This is 42 or 54, too few. The proof is complete.

**Scope.** This proves a half-degree budget for free edges at the quadratic order threshold and uses graph maximality throughout. It does not bound the number of free edges in a potential unrestricted counterexample or identify the first exceptional graph beyond the budget.
