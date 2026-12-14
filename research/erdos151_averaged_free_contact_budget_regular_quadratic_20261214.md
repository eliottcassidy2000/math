# Erdős #151: averaging the exceptional contacts gives a quadratic free-edge budget for regular graphs

A **safe** set contains no ambient maximal clique of size at least two. An edge is **free** if it lies in no triangle. The [linear free-edge theorem](https://github.com/eliottcassidy2000/math/commit/f9884323b6d79aa1f143990069ad77aa9c219ba9) uses the global number of free edges at each maximum-degree center. This note separates that global number from the number visible through the current link. In regular graphs, double counting then gives a quadratic free-edge allowance at the original quadratic order boundary.

## Statement

Let G have order n, maximum degree d≥6, and f free edges. Put K=n−floor(d²/2)≥0, and let Dmax be the set of its r maximum-degree vertices. Define
```
B  = floor((d−2)/4),         B1 = floor(d/2)−2,
J  = Σ_{xy free} (1_{x∈Dmax}+1_{y∈Dmax}),
C  = Σ_{xy free} (|N(x)∩Dmax|+|N(y)∩Dmax|).
```
If f<n−d−1 and
```
C < r(B+K)+(B1−B)J,
```
some maximum-degree open neighborhood extends to a safe set of size d+1.

For a d-regular graph at the boundary n=floor(d²/2), these conditions reduce to
```
f < nB / [2(d−B1+B)].
```
Indeed C=2df and J=2f, and the displayed bound already implies f<n−d−1. The allowed scale is asymptotically d²/12. For instance at d=10,n=50 the theorem permits **five** free edges, and at d=100,n=5000 it permits **789**. These are regular-graph cases, not the corresponding unrestricted maximum-degree statement or a solution to [Erdős #151](https://conjectures.io/problems/erdos151-erdos-151).

## One center: retain only what its link sees

For a maximum-degree center v put S=N(v), U=V minus N[v], F=G[S]. Let b(v) count the vertices of U with at least one free edge into S, and t(v) count the free edges incident to v. Suppose no maximum-degree neighborhood extends safely. Each ordinary exterior vertex (one not counted by b(v)) must see the endpoints of a link edge: all cliques wholly in S extend by v, and a clique through that exterior vertex would otherwise have size at most two and could not be ambient maximal. Link-isolated vertices are exactly the t(v) free neighbors of v.

**When t(v)>0.** Count ordinary incidences only into the d−t(v) nonisolated sites. Each of those sites has at most d−2 exterior neighbors, and each ordinary exterior vertex needs two such incidences. Hence
```
2(|U|−b(v)) ≤ (d−t(v))(d−2),
```
implying b(v)≥B1+K+(t(v)−1)(d−2)/2. In particular b(v)≥B+K+t(v)(B1−B), since B1≥B and (d−2)/2≥B1−B.

**When t(v)=0.** Suppose b(v)≤ B+K−1. Write |E(F)|=ceil(d/2)+h, let D be the sum of ambient degree deficits on S, E the number of exceptional exterior incidences into S, and R the sum of ordinary exterior degree surplus over two. The exact incidence budget is
```
D+E+R+2h ≤ 2+2b(v)−2K ≤ 2B.
```
Two link leaves at the same neighbor u are impossible. Their combined exterior degree minus u's exterior degree is at least d−1−D. It is at most E+R: ordinary visitors meeting u can pay that difference only from their surplus, and those missing u need a link edge off the two leaves. Since d−1>2B this is a contradiction.

Mark isolated link edges with a degree deficit or an exceptional contact at either end. At most D+E are marked. Unlike in the global linear-budget theorem, **no discount** for exceptional incidences is taken, since their endpoints may themselves have maximum degree. An unmarked isolated edge fails to be good only if its exterior contacts are unequal or if at least two common contacts have surplus. In either case it needs at least two surplus visits: unequal contacts occur in both directions because its two ends have the same full ambient degree, and any visitor at just one end must see another link edge to be ordinary. An ordinary exterior vertex with l≥3 link neighbors visits at most l−1 isolated edges, since it sees a link edge, and l−1≤2(l−2). Consequently at most R unmarked edges fail. At most 2B−2h isolated edges are therefore not good.

Each non-isolated-edge component has at least four vertices, or is a triangle, since the two-leaf obstruction excludes P₃. Such a component on z vertices spends at least z/2 in Σ(deg_F−1). The total excess is 2h+(d mod 2). Therefore the number of isolated link edges is at least floor(d/2)−2h, strictly larger than 2B−2h. A good edge ac exists.

The ends a,c are true twins. Their common exterior neighbors are independent: if two were adjacent, one has no surplus (there is at most one surplus visitor), so its sole possible triangle with S would extend by the other common neighbor. This would safely extend S. Thus N(a) is a star centered at c. Every vertex outside N[a] misses c by the twin equality; choose one incident to no free edge into N(a), excluding at most f of n−d−1 candidates. It safely extends N(a), and a has ambient degree d. The contradiction shows b(v)≥B+K when t(v)=0.

## Global incidence

Every occurrence counted by b(v) is witnessed by a free edge xy with v adjacent to x or y. A free edge has no common neighbor, so each endpoint contributes exactly its maximum-degree neighbor count to the incidence upper bound; multiple witnesses can only overcount. Thus Σ_{v∈Dmax} b(v)≤C. The lower bounds just proved sum to r(B+K)+(B1−B)J. This proves the theorem. The key is to average neighborhoods before paying for free edges, rather than charging the same global budget at every candidate center.
