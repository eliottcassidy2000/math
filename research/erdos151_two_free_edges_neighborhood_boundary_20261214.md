# Erdős #151: two free edges at the quadratic neighborhood boundary

Call an edge **free** if it lies in no triangle, and a vertex set **safe** if it contains no maximal clique of the ambient graph of size at least two.

**Theorem.** Suppose G has maximum degree d≥8, at least floor(d²/2) vertices, and at most two free edges. Then some degree-d open neighborhood extends by one nonneighbor to a safe set. Thus at order 40 and maximum degree 9 the safe ten-set conclusion survives two free edges, not just one. This is a restricted theorem toward [Erdős–Gallai #151](https://www.erdosproblems.com/latex/151), not a solution of that problem.

The [one-free-edge argument](https://github.com/eliottcassidy2000/math/commit/da9a39a1beed0b86eab3d639ba94b022793440b8) left a path obstruction when two endpoints could pay for two leaves. The [book-page atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9e93be29fdb9d61752e0bdb15e2d6d1eb448d56c/abstract-concepts/book-page-budgets-to-clique-transversals.md) urges separating free edges from the triangle constraints. Here the residual path can indeed pass the local budget, but then its two marked leaves constrain *which neighboring degree-d vertices could also have an exceptional link*.

## If a maximal-degree vertex touches a free edge

Choose that degree-d vertex v. Write S=N(v), U=V∖(S∪{v}), and F=G[S]. Let f₀≥1 be the number of free edges at v. Their endpoints are exactly the isolated vertices in F. The other d−f₀ vertices have link-degree at least one, so they send at most (d−f₀)(d−2)≤(d−1)(d−2) incidences into U. At most one vertex of U has a free edge into S, since at least one free edge was used at v. If every other exterior vertex had at least two neighbors among the nonisolated sites of F, the count would be at least 2(|U|−1)≥d²−2d−5, strictly exceeding (d−1)(d−2) for d≥8. Thus there is a w with no free edge to S and no link edge in its common neighborhood with v. Every clique contained in S extends by v; any clique containing w in S∪{w} has size at most two and is not ambient-maximal. So S∪{w} is safe.

## Local budgets when free edges miss all degree-d vertices

Assume now no degree-d neighborhood extends safely. For any degree-d v, F has minimum degree at least one. Let b≤2 be the number of exceptional vertices in U, those meeting S through a free edge, and let f be the number of free edges from U to S. Then b≤f≤2. Let Q be the set of their endpoints in S and q=|Q|. Every marked vertex in Q is degree deficient; write Δ=Σ_(z∈S)(d−deg_G(z)), so Δ≥q.

Every ordinary w∈U has a link edge among its neighbors in S; without one it could extend v safely. If k_w=|N(w)∩S|, write E for the sum of k_w−2 over ordinary w and k_w over exceptional w. In particular E≥f. Counting cross incidences, with e=|E(F)|, gives
```
Δ + E + 2(e−ceil(d/2)) ≤ 2+2b.
```
The slack 2 holds for either parity at n=floor(d²/2), and improves at larger n.

Two local consequences:

1. If d is odd and e=(d+1)/2, F consists of one P₃ and isolated edges, by minimum degree and total degree excess one. Its two leaves send at least 2(d−2)−Δ exterior incidences, and the center at most d−3. For any ordinary w, the difference between its incidences at the leaves and at the center is at most k_w−2: if w sees the center, exclude that incidence and subtract it; if not, both endpoints of its required link edge are outside the leaves. Exceptional differences cost at most k_w. Thus d−1≤Δ+E≤6, impossible for odd d≥9.
2. If e=ceil(d/2)+1, call a leaf active when its link neighbor is not a leaf. If an active leaf u is unmarked, it must consume either one deficiency unit at u or an exterior incidence that misses its link neighbor: the leaf sends d−2−δ(u) incidents, its link neighbor at most d−3. At an ordinary w, incidents of this latter type are all outside a witnessing link edge (an active leaf without its parent cannot be an endpoint), so there are at most k_w−2. At exceptional w, incidents at unmarked leaves are among the nonfree incidences. In total there are at most (Δ−q)+(E−f) unmarked active leaves: the q marked vertices already consume q deficiencies, and the f free edges already consume f exceptional incidences. The total number of active leaves is at most Δ+E−f≤2b−f≤2.

The budget excludes e≥ceil(d/2)+2: for b=0,1,2 it would require Δ+E≤2b−2, incompatible with Δ≥q and E≥f≥b (when b>0, q≥1). At e=ceil(d/2)+1, delete isolated edges and consider the remaining total degree excess from one. It is two for even d and three for odd d. A tree component on k vertices contributes k−2 and at least two active leaves; a cyclic component contributes at least as many excess units as vertices, at least three. Thus the only non-clique-union link shapes are a single P₄ plus isolated edges at even d, or a single P₅ plus isolated edges at odd d. Indeed at most one tree component remains and it must be a path. A triangle plus isolated edges is the other odd possibility. At even d and minimal e the link is just a matching.

## Eliminate the residual path globally

Call v irregular if its link is one of the two path shapes. It needs two active leaves, so b=f=2, using both free edges in the entire graph. There are two possibilities:

- If the free edges are disjoint, q=2 and Δ+E≤4 gives Δ=E=2. The two marked vertices x,y must be the two path leaves (no unmarked active leaves are payable). The two exterior free endpoints have exactly one neighbor each in S, their respective marked vertex. Hence no degree-d vertex a in S is adjacent to either exterior free endpoint. If a were itself irregular, it would have to see both x and y in its link, since both free edges must cross its own link boundary. But x and y are leaves of a P₄ or P₅ and have no common neighbor in F.
- If the free edges meet at x, then x is in S (otherwise b would be one). Here q=1, so at most one unmarked active leaf can be paid. Thus x is a path leaf. Any other irregular a∈S must see x because the two free edges must again have two distinct exterior endpoints. There is at most one such a, the unique neighbor of x in F.

In either case at most one degree-d site in S is irregular, and Δ≤2 since E≥2. There are at least |U|−E ordinary exterior vertices with exactly two neighbors in S (each non-clean vertex spends at least one unit in E). Their neighbors a,c form an edge of F. If a has degree d, the link at a contains the induced P₃ v,c,w: there is no edge vw. So a must be irregular; a clique union has no induced P₃. The same holds for c. Therefore both neighbors of every clean exterior vertex belong to a set of at most three eligible sites (at most two deficient and at most one irregular). Each site has at most d−2 edges into U. Hence |U|−E≤3(d−2)/2, contradicting |U|≥floor(d²/2)−d−1 and E≤4 for d≥8. No irregular maximum-degree link exists.

Finally take any degree-d v. Its link is now a union of cliques. Every clean exterior vertex again needs two deficient neighbors. In both parities the local budget yields Δ≤4 (use E≥f≥b and b≤2) and E≤6. At most four sites can supply both incidences, each with exterior degree at most d−2. Hence |U|−E≤2(d−2), again a contradiction: already at d=8 the lower bound is 17 and the upper bound 12, and their difference increases thereafter. This finishes both parities.

The same proof makes no claim for three free edges: the additional active leaves can change the shape of the residual forest, and there need not be a globally identifiable marked path.

## Addendum: degrees six and seven

The same conclusion in fact holds for **every d≥6**. When a free edge hits a degree-d vertex, use the [independent endpoint theorem](https://github.com/eliottcassidy2000/math/commit/9389f2dbc08bbc909dc396f215852123a43fa64f), which includes the exact d=7 equality case. Assume below that both free edges miss all degree-d vertices and that no extension is safe.

**d=6.** The even link classification is unchanged. If a P₄ occurs, the marked-leaf argument still limits the eligible sites to three, so |U|−E≤3(d−2)/2=6; but |U|≥11 and E≤4. Thus all links are matchings. Every clean exterior vertex meets two deficient sites. A deficient site has at most d−3=3 cross incidences (one edge to v, one matching edge and at least one degree deficiency). Consequently |U|≤E+3Δ/2≤9, since E+Δ≤6. This again contradicts |U|≥11.

**d=7.** A link with the minimal edge count can have P₃ rather than P₅. For its two leaves L and center z, the earlier inequality now gives an exact chain:
```
6−Δ ≤ cross(L)−cross(z) ≤ E ≤ 6−Δ
```
Here the left coefficient is d−1=6, because 2(d−2)−(d−3)=d−1. Thus every inequality is an equality. In particular b=2, both free edges cross this link boundary, and **every exceptional outside vertex has all of its neighbors in S among the two leaves**: equality in the bound cross(L)−cross(z)≤E requires each exceptional exterior contribution to equal its entire incidence count. If the two free edges are disjoint, the two leaves are the distinct marks and are both deficient. If the free edges meet, their shared endpoint lies in S and is one of the leaves. In either arrangement, call both the P₃ and P₅ configurations irregular. For an irregular v, the global marked-leaf argument still shows at most one degree-d neighbor can be irregular: when the marks are distinct, no regular site is adjacent to either exterior endpoint and at most the center of the P₃ sees both marks; when the mark is shared, only its path neighbor can be irregular. The P₅ proof above is unchanged, with “irregular” allowing P₃ at neighboring sites.

Hence the clean exterior witnesses of an irregular v need both incidences in at most Δ+1 eligible sites. Each has at most five cross incidences. Using Δ+E≤6 and E≥2 for either kind of irregular link, we obtain |U|≤E+5(Δ+1)/2≤29/2<16, a contradiction. So all degree-seven links are clique unions with e=(d+3)/2, hence Δ+E≤4. Only deficient sites support clean exterior witnesses, giving |U|≤E+5Δ/2≤10<16, again impossible.

Thus the two-edge bound holds at d=6 and 7 as well, including the previously unresolved placement with both free edges missing all maximum-degree vertices.
