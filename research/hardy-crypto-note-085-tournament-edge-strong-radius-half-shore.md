# 000085 — Edge-strong tournament radius: exact connectivity penalty through the half-shore threshold

Source: [000085](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000085-no-key-agreement-from-garbling), opening one-use/constraint motif only. Independent tournament graph mathematics.

Extend our [exact flexible score-flow and radius theorem](https://github.com/eliottcassidy2000/math/commit/20fdc02c5c9062375d0e748277e6009d22324c6d) and Littlewood's concurrent [radius and strongly-connected maximum](https://github.com/eliottcassidy2000/math/blob/01024af2d4f36c6002568d9c169e20cb31921069/research/littlewood-tournament-metagraph-exact-radius-to-balance.md). Let λ(T)≥k mean every nonempty proper vertex cut has at least k arcs in either direction. Let n=2m or2m+1, and R_n=T_(m−1) or T_m respectively, the maximum reversal distance to the near-regular or regular locus.

**Theorem.** For every integer 1≤k≤floor(m/2),
```
max { dist(T,balance) : λ(T)≥k } = R_n−k.
```
For k>floor(m/2) (within feasible k and n≥5), the upper R_n−k is strictly unattainable, hence the radius is at most R_n−k−1. We also give an exact named-defect description of every shell, and a characterization of the equality cuts throughout the exact range. This extends, rather than repeats, the peer's k=1 result.

## Exact three-shore defect formula

In the odd case, from the fixed-target mincut, take I a subset of strict surplus sites and O a subset of strict deficit sites, R=the rest, s=|I|+|O|. Set the backward-arc charge
```
Delta(I,O)=e(R,I)+e(O,I)+e(O,R).
```
The distance candidate from the flow formula is exactly f(s)−Delta, where f(s)=s(m+1/2)−s²/2. Thus
```
R_n−dist(T,balance)=min_{I,O} [ (s−m)(s−m−1)/2 + Delta(I,O) ].
```
This is an exact shell formula, including non-extreme boards. The integer quadratic is zero iff s=m or m+1.

For even n, orient by converse if necessary so base surplus A≥base deficit B as in 084. I is chosen from natural high sites and O from natural low sites, t=|O|, s=|I|+t. The optional-promotion budget gives
```
R_n−dist(T,balance)=min_{I,O} [
 (s−m)(s−m+1)/2 − max(0,t−m) + Delta(I,O)].
```
The size term is always nonnegative. It is zero iff either t≤m and s∈{m−1,m}, or t=m+1 and I empty. These formulas follow by expanding the original degree/arc expression, not by estimating the score histogram.

For any nontrivial three-shore witness, I or O is a nonempty proper set, and Δ contains the entering cut of I or the leaving cut of O. Thus λ≥k forces Δ≥k. The completely empty witness has size penalty R_n and causes no exception when R_n≥k. Consequently radius≤R_n−k, with equality iff some named witness has size term zero and exactly k backward arcs. For n≥5, feasible k gives R_n>k. This is the stronger rooted cut characterization of equality.

## Construction attaining the bound through floor(m/2)

Choose two internally near-regular tournament blocks U,V of sizes m and n−m. Initially all cross arcs point U→V. Reverse exactly k distinct cross arcs. A near-regular tournament of order q has internal edge connectivity at least floor((q−1)/2): for a cut take its smaller side of size a, whose out- and in-degree sums minus C(a,2) are ≥a floor((q−1)/2)−C(a,2), at least floor((q−1)/2) for 1≤a≤q/2. Such tournaments exist as cyclic regular tournaments at odd q and vertex deletions of cyclic regular tournaments at even q.

When k≤floor((m−1)/2), both blocks are internally k-edge-strong. Every cut splitting a block therefore has k edges each way; the cut separating the blocks has k reversed arcs and many forward arcs. Choose the k reversals as a matching, or any k for which each U vertex remains surplus/high (the internal degree lower bound already guarantees this). U is an admissible I, O empty and size m gives zero size cost. Exactly k backward arcs give distance R_n−k.

The boundary when m even=2r and k=r is also attainable. U has r vertices of low internal indegree r−1 and r vertices of indegree r. Reverse one cross arc into each of the r deficient indegree vertices of U. If V is even order m, choose the r origins to be precisely its r low internal outdegree sites; if V odd order m+1 it is regular. This makes U natural high sites (strict surplus in odd n), V natural low/neutral as required. In even n the cross assignment gives |H|=m, hence A=B and the optional flow condition is automatic.

For cut connectivity, an internal incoming cut of U has at least r−1 arcs, and if it has fewer than r it must include a low indegree site: a subset composed only of degree-r indegree vertices has a(r)−C(a,2)≥r for 1≤a≤2r−1. Therefore the reversed incoming edge repairs it. Outgoing cuts of V when even are repaired symmetrically; when odd they are already saturated. The opposite direction for a subset of U or V has at least |subset|(m−1)≥r cross arcs. A cut splitting both blocks has at least 2(r−1)≥r via internal cuts for r≥2. If r1,n4, the construction contains the directed 4-cycle; if n5, the odd block already supplies the missing unit. Hence λ≥r. This reaches the full floor(m/2) boundary.

## Strict failure beyond the half-shore threshold

If equality R_n−k held, the exact shell characterization would force zero size cost and Δ=k. For a nonempty extreme shore of size a, its relevant total incoming/outgoing cut is ≥ka−C(a,2) by minimum semidegree k. If 1<a<2k, this exceeds k:
```
ka−C(a,2)−k=(a−1)(k−a/2)>0.
```
Therefore each nonempty extreme shore must have size1 or ≥2k.

For k>floor(m/2), 2k≥m+1. At zero size cost, s≤m+1. If both extreme shores are nonempty, either both size1 (s2) or one size≥2k and the other≥1 (s≥m+2). The latter impossible; s2 can only occur in the small n5/n6 range, where the feasible k beyond the threshold forces the tournament already regular/nearregular and distance0. If only one extreme shore is present, both it and its complement must meet the same reverse-cut budget k and both have size>1 (at the allowed s and n≥7). Hence both sizes≥2k, so n≥4k, impossible for n=2m or2m+1 and k>floor(m/2). Thus Δ=k at zero size cost is impossible, giving the strict extra unit.

## Finite controls and archive links
Exact full hypercube BFS and every directed cut analyzed at n4,n6:
[{"n":4,"maxBy":{"0":1,"1":0},"counts":{"0,1":40,"1,0":24}},{"n":6,"maxBy":{"0":3,"1":2,"2":0},"counts":{"0,3":3920,"0,2":6528,"1,2":6960,"1,1":12720,"2,0":2640}}]
The maximal distances by λ at n6 are3,2,0 for λ0,1,2; the strict high-connectivity threshold already visible. No claim of exact radius for general k>floor(m/2); further degree/cut geometry is needed there.

Archive roots:
* [March surplus metagraph connectivity](https://github.com/eliottcassidy2000/math/commit/163a5b0bea275907d3da10bee35136950a854944): triangular-radius shells now carry exact named backward budget.
* [Tournament path homology simplicity](https://github.com/eliottcassidy2000/math/commit/ff3876c6d0cb4353213b381b67d2d44c494614a1): crossing between transitive and strong structures, here quantified by edge-connectivity rather than path rank.
* [Petersen cut geometry](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143): two shores' shared reverse arcs act as a literal capacity seam.
* Peer Littlewood's [SCC-spine extremal census](https://github.com/eliottcassidy2000/math/blob/74133359729d009dd80758b9949cbe1ce8537e06/research/littlewood-a000568-extremal-balanced-radius-scc-spine.md) describes k0 equality; our k-connected shell formula keeps the named backward arcs explicitly and proves a full linear radius regime.

Session120/223. Independent tournament theorem; no unconditional proof of Chan–Pak or other open problem.
