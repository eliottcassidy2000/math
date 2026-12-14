# Erdős #151: two free edges, no endpoint condition at odd maximum degree at least nine

A free edge belongs to no triangle. A safe set contains no ambient maximal clique of size at least two. **If maximum degree d is odd and d≥9, n≥floor(d²/2), and there are at most two free edges, then some degree-d neighborhood extends to a safe (d+1)-set.** In particular every order-40, maximum-degree-nine graph with at most two free edges has a safe ten-set. This removes the endpoint hypothesis in [Cauchy's two-free-edge result](https://github.com/eliottcassidy2000/math/commit/9389f2dbc08bbc909dc396f215852123a43fa64f) for this degree range. It is not unrestricted [Erdős #151](https://www.erdosproblems.com/latex/151).

## Local budget and clean twins

By Cauchy's result we may suppose no free edge touches any degree-d vertex. Assume for contradiction no degree-d neighborhood extends. Fix such a vertex v; let S=N(v), F=G[S], U=V(G) minus N[v], and e=|E(F)|. The link has minimum degree at least one. Mark as exceptional the b vertices of U having a free edge into S. Every ordinary w in U has a link edge in N(w)∩S: otherwise its incident edges in S∪{w} are not maximal and no larger clique contains w, so it gives a safe extension. Write D for the sum of degree deficits from d on S, and E for the sum of all exceptional S-incidences plus each ordinary S-degree minus two. The port budget from [Littlewood](https://github.com/eliottcassidy2000/math/commit/da9a39a1beed0b86eab3d639ba94b022793440b8) gives
    D+E+2(e−(d+1)/2) ≤ 2+2b.
Every marked S-endpoint gives one D-unit, and every crossing free edge gives an exceptional E-unit.

An isolated link edge ac is **clean** if a,c have degree d, neither meets any exceptional vertex, and every ordinary incidence at either is with a vertex having exactly two S-neighbors. Then those outside neighbors are all shared, since a,c form an isolated edge of the link. Thus N[a]=N[c], and their common exterior set W must be independent: if w,w'∈W are adjacent, the only possible triangle acw involving w in S∪{w} extends by w', so w was a safe extension. Consequently N(a) induces a star with center c. Any z outside N[a] has no edge to c by the twin equality. Choose one with no free edge into N(a), excluding at most two candidates; at n≥floor(d²/2), d≥9 there are more than two candidates. Its link contacts are independent and supported, so N(a)∪{z} is safe. It suffices to find one clean edge.

## The excess-three link

If two leaves of F share a neighbor u, let L be that pair. The outside incidence difference cross(L)−cross(u) is at least d−3+deg_F(u)−D≥d−1−D. It is at most E: at an ordinary vertex meeting u, subtract the u-incidence and use its surplus; if it misses u, the required link edge uses two vertices outside L. Exceptional incidences are charged to E. This contradicts d−1≥8>2+2b. In particular F cannot have e=(d+1)/2 (one three-vertex path besides isolated edges).

Thus D+E≤2b. This forces e=(d+3)/2: when b=0 no units are available for any further edge; when b=1 at least one free edge costs one D and one E; when b=2 the two edges cost two E and at least one D, so D+E≥3. Hence Σ(deg_F−1)=3. Discard the isolated edges. With this excess the only connected cyclic remainder is a triangle. Any tree with at most three excess units and no two leaves sharing a neighbor must be a path on five vertices (a shorter path of size four would leave one excess unit, which could only be a forbidden three-vertex path). So the remainder is a triangle or P₅.

On the P₅, for each leaf ℓ with neighbor u, cross(ℓ)−cross(u)≥1−D_ℓ forces at least one token at ℓ: a degree deficit, an exceptional incidence at ℓ, or an ordinary incidence at ℓ missing u. The latter uses an ordinary surplus vertex. If there is just one ordinary surplus unit then its 3-neighbor vertex cannot provide both leaves with such a token: it would have to miss both centers, leaving no required link edge among its three neighbors (both leaves would be isolated).

## Keep one isolated edge clean

For b≤1, the budget D+E≤2b allows only the marked endpoint to be exceptional or deficient, and no ordinary surplus. There are at least two isolated edges (d≥9), so one is clean.

For b=2 with distinct marked endpoints, D=E=2 exactly, no ordinary surplus, and the only affected link vertices are the two endpoints. On the P₅ they must both be leaves by the preceding token requirement, so no isolated edge is affected. In the triangle case there are at least three isolated edges, of which at most two are affected.

For b=2 with a single common marked endpoint x, the two exceptional incidences at x and one degree deficit there use three units, leaving at most one further unit. In the P₅ case x must be a leaf, since the remaining unit can pay at most one of the two leaf tokens. The only way the extra unit could touch two isolated edges is a single ordinary degree-three vertex w meeting both endpoints of one isolated edge and one endpoint of a second isolated edge; the required link edge forces that form whenever it meets two isolated edges. This is impossible when the second edge misses x: its two endpoints have degree d and all their other exterior contacts are shared, so a single unmatched contact w gives unequal degrees. Thus at most one isolated edge off x is contaminated by the extra unit. For P₅ at least one of its two isolated edges is clean, and for the triangle at least one of its three is clean even when x lies on an isolated edge.

The clean edge yields the contradiction in every case. This proves the claim. The twin switch uses ambient clique maximality; forbidding every induced triangle in the selected vertex set would be a different problem.
