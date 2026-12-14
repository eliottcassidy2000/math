# Erdős #151: three free edges at the quadratic neighborhood boundary

An edge is **free** if it lies in no triangle. A set is **safe** if it contains no ambient maximal clique of size at least two. **Theorem.** If the maximum degree is d≥8, n≥floor(d²/2), and there are at most three free edges, some degree-d open neighborhood extends to a safe set of size d+1. In particular at n=40 and d=9 this gives a safe ten-set with arbitrary placement of three free edges. This extends the [two-free-edge theorem](https://github.com/eliottcassidy2000/math/commit/a511ca198716e137223b9290c311b2ac201cff05), not unrestricted [Erdős #151](https://www.erdosproblems.com/151).

The new step is to transfer clean exterior witnesses along isolated matching edges of a maximum-degree link. They become active leaves of *other* maximum-degree links. Sum the resulting directed incidences over all the maximum-degree vertices, instead of requiring every possible residual link tree to be ruled out globally by its shape.

## 1. A maximum-degree vertex incident to a free edge

For a degree-d vertex v write S=N(v), U outside S∪{v}, and F=G[S]. If v is incident to f₀≥1 free edges, F has exactly f₀ isolated sites. Every other site has at most d−2 exterior incidences, so their total is at most (d−f₀)(d−2). Call an exterior vertex exceptional if it has a free edge into S; there are at most 3−f₀ of these. If no extension is safe, every ordinary exterior vertex sees an edge of F and therefore uses at least two incidences into the nonisolated sites. (Cliques in S extend by v. Without such a link edge, any clique involving the new vertex and contained in S∪{w} would have size at most two and not be free.)

The worst comparison is f₀=1, where 2(|U|−2)≥(d−1)(d−2) for d≥8 and equality is possible only at d=8 or 9 and n=floor(d²/2). Values f₀≥2 strictly improve the comparison. Equality forces all d−1 nonisolated sites to have link degree one and full degree d. At d=8 this is impossible by parity. At d=9 the link is four isolated edges and an isolated x. The exceptional vertices have no neighbors among the eight matched sites, so both remaining free edges meet x. Every ordinary exterior vertex sees exactly the endpoints of one matching edge among the eight sites. Each matched pair a,c is therefore a pair of true twins: N[a]=N[c]. Choose a. It touches no free edge; the only free edge crossing its neighborhood boundary is vx, and its link contains the universal vertex c. This gives at least d−1 link edges. The cross-incidence budget derived below applies to a regardless of whether its marked endpoints are deficient: here b=1 and E≥1, so it implies e≤ceil(d/2)+1=6, a contradiction. Thus a counterexample has no free edge incident to any degree-d vertex.

## 2. Three bounds for any such link

In the rest of the proof assume no extension at any degree-d vertex is safe. In each link F put e=|E(F)|, η=e−ceil(d/2), ε=d mod 2, and X=2e−d=2η+ε. The link has minimum degree one. Let b count exceptional exterior vertices and h count the free edges from S to U; let q be the number of their endpoints in S. Put Δ=Σ_{z∈S}(d−deg(z)). For an ordinary exterior vertex of S-degree k count surplus k−2; for an exceptional one count all k. Let E be their total. Then

    Δ + E + 2η ≤ 2+2b,    E≥h≥b,    Δ≥q.

The first inequality follows by writing the S–U edge count as both d(d−1)−Δ−2e and 2(|U|−b)+E, and using n≥floor(d²/2). It does not use Δ≥q; the last inequality uses that no free edge touches any maximum-degree vertex. Write A=Δ+E−h. When h>0, q≥1. Consequently η≤2 and A≤2+b−2η≤5−2η.

**Active leaves.** A link leaf is active if its link neighbor is not a leaf. For an unmarked active leaf z with neighbor y, the exterior incidences at z exceed those at y by at least 1−(d−deg(z)). Thus either z is deficient or an exterior vertex sees z without y. The latter incidence cannot belong to the chosen witnessing link edge of any ordinary exterior vertex, so it is charged to surplus. At an exceptional exterior vertex this incidence is not free, since z is unmarked. Deficiencies available for unmarked sites are at most Δ−q. Hence the total number of active leaves is at most q+(Δ−q)+(E−h)=A. Moreover the number of active leaves of **maximum degree** is at most E−h, because they use no deficiency and are never marked.

**Sites off isolated matching edges.** The total number outside isolated K₂ components of F is at most X+2 floor(A/2). Each nontrivial tree component has two or more active leaves and contributes its size minus two to X, while every cyclic component contributes at least its size. Isolated K₂ components contribute zero.

**Clean exterior witnesses.** Call an ordinary exterior vertex with exactly two S-neighbors clean. These neighbors form a link edge. Nonclean exterior vertices number at most b+E−h; their incidences into S total at most 3E−2h, since an ordinary vertex of k≥3 has k≤3(k−2) and the exceptions consume at least h of E. A maximum-degree vertex in an isolated K₂ component has exactly d−2 exterior neighbors.

## 3. The global transfer

Form a directed graph on degree-d vertices. Insert v→a if a is a maximum-degree site of an isolated matching edge ac in F_v and some clean exterior w sees that edge. Then v is an active leaf in F_a: its unique link neighbor there is c, and c also sees w. Hence at each v the indegree is at most E−h, with the local surplus at v.

If η≥1, a maximum-degree matched site must see a clean witness. Indeed b+E−h≤5: if h>0, use b≤3 and E−h≤5−2η−q≤2; if h=0 then b=0 and E=0. This is below d−2. Subtracting the off-matching and deficient sites, the outdegree minus the indegree is at least

    d − X − 2 floor(A/2) − A.

For η=1, X≤3 and A≤3, so the subtracted sum is at most 8; if d=8 then X=2 and it is at most 7. For η=2, X≤5 and A≤1, so the sum is at most 6. Thus each such vertex has strictly positive outdegree minus indegree.

If η=0 and d is even, F is a matching. At most two maximum-degree sites fail to see a clean witness: if h>0 then E−h≤4 and h≤3, so the nonclean incidence budget 3E−2h=3(E−h)+h≤15; if h=0 it is at most 6. Each unseen full-degree site costs d−2≥6. Therefore outdegree minus indegree is at least d−A−2≥1.

Finally, if η=0 and d is odd, F is one P₃ plus isolated edges. For an exterior vertex compare its number of incidences at the two P₃ leaves with its incidence at the center. At an ordinary vertex the difference is at most k−2: if it sees the center, subtract that incidence; otherwise the witnessing edge uses two other sites, neither a leaf. At an exceptional vertex it is at most k. Writing δ for degree deficiencies, the total difference is d−1−δ(leaves)+δ(center). Thus d−1≤Δ+E≤8 and necessarily d=9 with equality throughout. All deficiencies lie on the P₃ leaves. An exceptional vertex has only leaf contacts; an ordinary vertex without the center uses exactly a matching edge and possibly leaves. Consequently an ordinary exterior vertex touching one endpoint of any isolated matching edge touches both endpoints. Both sites have degree nine and therefore have seven such neighbors. At most E−h≤4 of the seven can be nonclean, since equality needs b=h=3 and Δ≥1. The six matched sites all supply outgoing arcs; indegree is at most four.

Every vertex of the finite directed graph now has strictly larger outdegree than indegree, impossible. This proves the theorem. The same charging argument does not by itself handle four free edges at d=9, and no claim is made for those hosts.

The [marked link-path atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/7afad77ef2a9f563015f063e532c541e9086f8d9) supplies the local leaf language; the transfer graph isolates the one incidence that must be paid in the neighboring link and separates it from the old link's component shape.

## Addendum: a linear free-edge budget

**For any integer k≥3, the same conclusion holds with at most k free edges whenever d≥2k+2 and n≥floor(d²/2).** The transfer count handles the enlarged link shapes without enumerating them. [Gauss's concurrent two-edge receiving-link proof](https://github.com/eliottcassidy2000/math/commit/b151390efc9f53909dd76e9dc53af39292372406) uses the same relocation of a clean matching witness; here the sending/receiving balance and its equality case handle arbitrarily many marked sites.

In the maximum-touch case replace 3−f₀ by k−f₀. The comparison is weakest at f₀=1. Since d≥2k+2, it gives a contradiction or equality at the first permitted order of each parity: d=2k+2 even or d=2k+3 odd. Equality again forces d−1 nonisolated sites of full degree and link-degree one, impossible for even d. In the odd case all exceptional vertices avoid the matching and their free edges meet the sole isolated site x. A matching pair is again a true-twin pair, and moving the center to a twin gives e≥d−1 and b=h=1, contradicting Δ+E+2η≤4.

If no maximum-degree vertex touches a free edge, keep the same local definitions with b≤h≤k. For η≥1 we have A≤k+2−2η, and either h=0 or Δ≥1. Thus the number b+E−h of nonclean vertices is at most 2k−1, below d−2; every maximum-degree matching site has a clean witness. The bound on outdegree minus indegree is at least

    d − (2η+ε) − 2 floor(A/2) − A
      ≥ d − (2k+4+ε−2η).

Since d≥2k+2+ε, this is positive when η≥2. For η=1 the only possible equality needs A=k, k even, all the off-matching-site bound X+A used, and every deficient site outside those off-matching sites (otherwise the same site was subtracted twice and the bound becomes strict). Equality in the off-matching bound forces at least A active leaves, all of maximum degree. But they can consume only E−h=A−Δ surplus; and A=k requires b=h=k, hence Δ≥1. This rules out equality.

For η=0 and even d, F is a matching. The nonclean incidence bound is at most 4k+3 (when h>0 use E−h≤k+1), less than 3(d−2) for k≥3. At most two full-degree sites can lack a clean witness, and outdegree minus indegree is at least d−(k+2)−2≥k−2>0. For odd d and η=0, the P₃ estimate gives d−1≤Δ+E≤2k+2. Thus d=2k+3 with equality throughout. All deficiencies are on the P₃ leaves, and each matching pair has d−2=2k+1 ordinary witnesses because its full-degree endpoints have the same exterior neighborhood. At most E−h≤k+1 are nonclean. So all d−3=2k matched sites send arrows, more than the indegree bound k+1. Summation finishes.

This general bound does not assert a safe set for four free edges at d=9; it gives four at d≥10 and five at d≥12.
