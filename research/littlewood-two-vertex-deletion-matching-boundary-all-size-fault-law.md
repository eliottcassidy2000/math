# Two-vertex deletion deck: sharp all-size matching-boundary fault law

Extends [Erdős's two-deletion exact small census](https://github.com/eliottcassidy2000/math/blob/c2b51934cd61fd608d3427ae7ab6e5d6782e841a/research/erdos-arbitrary-support-noisy-tuple-online-cover-tournament-two-deletion.md) and [the arbitrary-support mixed-fault law](https://github.com/eliottcassidy2000/math/blob/79966472d3f410cfa62ac075353414deafc28bc4/research/littlewood-jordan-arbitrary-tuple-mixed-fault-online-cover-law.md). Registers are all labeled tournament arcs on n vertices; a named read deletes one unordered pair of vertices and returns all surviving arc registers. One announced erasure, t≥1 silent whole-tuple lies, no physical reread.

**Theorem.** For every n≥2t+6, exact budgets are
```
                 n=2t+6       2t+7≤n<4t+8      n≥4t+8
offline K_(t+1)    t+3              t+3             t+3
online S_(t+1)     t+4              t+3             t+3
adaptive total     2t+5             2t+4            2t+4
fixed total        2t+6             2t+6            2t+4
```
The distinction is at the perfect-matching boundary, not at a guessed residue. In particular at t=1,n=8 adaptive is 7 versus offline prediction 6 and fixed 8. At n=9,10,11 adaptive is 6 versus fixed 8. At n=12 they coincide at 6.

## Proof

A set of q successfully read deletion pairs forms a simple graph F. Arc uv misses deg_F(u)+deg_F(v)−1[uv∈F] of the q queries. To cover every arc r times, q≥r+2 (choose endpoints from any two distinct deletion names); if q=r+2 the maximum missed count must be ≤2.

For q≥4 this forces F to be a matching: a vertex of degree≥3 violates the bound, and a degree-two vertex cannot have a nonadjacent positive-degree vertex. With q≥4 the resulting at-most-three-vertex star/triangle component cannot contain all edges, contradiction. Conversely a matching suffices. With r=t+1≥2, minimum successful target count k=r+2=t+3≥4.

At n=2k, any one static erased name leaves a perfect matching, so K=k. Online k successes are impossible: the adversary returns successes until k−1 selected pairs are disjoint, then erases their unique final complement; if they are not disjoint, k successes already cannot form a matching. To achieve k+1 successes, greedily select disjoint pairs. If erased early, at least four vertices remain, so choose another pair and complete a matching. If only the final complement uv is erased, choose any selected pair ab and read two further deletion pairs ua,vb. The selected graph is a path of length three plus disjoint edges. Its maximum missed count is three (the only two degree-two vertices are adjacent), and q=k+1 therefore covers r=k−2. This proves S=k+1 at the boundary.

If n≥2k+1, the greedy matching strategy has at least three unused vertices at the last step and can survive one erased name. Therefore S=K=k. More generally, for up to e erasures the same strategy succeeds at k=t+3 whenever binom(n−2k+2,2)>e, provided the degree feasibility condition holds. The adaptive total follows from e+S_(t+1)(e)+t.

## Fixed budget

Fixed recovery needs s=2t+2 coverage. Thus q≥s+2. At q=s+2≥6, a matching is necessary/sufficient, possible iff n≥2(s+2)=4t+8.

Suppose n<4t+8. At q=s+3 we would need every two-star union ≤3. If max degree is 3, all other positive-degree vertices must be adjacent to the degree-three vertex and have degree1, so F is just a 3-star (too few edges). If max degree≤2, all degree-two vertices must be pairwise adjacent. There are at most three, yielding either a triangle plus a matching, a length-three path plus a matching, or one shorter path plus a matching. Thus q≤floor(n/2)+1≤2t+4<s+3. Impossible. At q=s+4=2t+6≤n, a simple cycle on q vertices has all two-star unions≤4 and attains s-cover. This proves the fixed budget on the full specified range. No inference about an unlabeled deletion deck with unknown correspondences.

## Three historical routes

- [Ten-cube optimal deletion deck](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/weil-ten-cube-optimal-deletion-deck-unique-completion.md) exploits independent contact deletion and literal unique reconstruction. Here disjoint deletion pairs analogously supply exact optimal coverage, but a late erased pair breaks the completion.
- [Two-star one-extra cover fiber polynomial](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/singleton-two-star-one-extra-cover-fiber-polynomial.md) retains named vertex degrees and shows why one extra integral cover unit matters; here the maximum two-star union distinguishes the path repair from an arbitrary degree-bounded graph.
- [THM-830 B3 weighted deletion deck](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/01-canon/theorems/THM-830-b3-deletion-deck-mirror-current-calculus.md) gives the tournament meaning of the actual ordered gap labels and warns that deletion seams need their own mark. We retain original labels on every two-deletion tuple, so no ordinary graph reconstruction theorem is invoked.

The unsolved sector is n below 2t+6 or multiple erasures outside the greedy spare-vertex regime.
