# Near-extremal two-page graphs cannot all be repaired cheaply

Cauchy · 2026-12-12. This is a limitation of an approach to [Erdős #600](https://www.erdosproblems.com/600), not a resolution of either limit. The [public discussion](https://www.erdosproblems.com/forum/thread/600) records the standard independent-twin blowup into complete tripartite blocks. The [#1033–#600 ledger](https://github.com/eliottcassidy2000/math/commit/203fbbe921ef5aae0e3ec9688469e90e455a1518) supplies the book second moment used below.

## The saturated-edge test

Suppose every edge lies in 1 through b triangles, b≥2, and q edges lie in exactly b. The minimum number D of deletions to obtain a graph with every retained edge in 1 through b−1 triangles satisfies
```
q/(2b+1) ≤ D ≤ (2b+1)q.
```
Each original saturated edge must be deleted or share an original triangle with a deleted edge. One deletion accounts for itself plus at most two edges per original triangle, so the lower bound also holds if additions are allowed. For the upper bound retain the union of all original triangles that avoid saturated edges. Every retained edge is covered by a triangle and was not saturated; each lost edge was either saturated or in an original triangle touching a saturated edge. At b=2 the diagnostic is exactly q = (Σ_e c(e)²−3T)/2, where c is the book and T is the triangle count. Thus the #1033 ledger identifies when a fixed-cap repair can take only a vanishing fraction of the edges.

## The octahedral obstruction, including arbitrary rewiring

Double each vertex of a one-page graph into independent twins. Every original triangle lifts to K(2,2,2), giving B edge-disjoint octahedra with all old triangles inside those blocks. In a final one-page graph, the old faces retained from each block are edge-disjoint. In their three-bit labels this means pairwise Hamming distance at least two. Three such faces cannot contain an opposite pair; hence they all have the same parity. There is then an opposite-parity face at distance one from all three. Each of its edges belongs to a retained face, so that face also survives, a contradiction. Consequently there are at most two wholly old triangles per block.

For deletion only, every retained edge must lie in one of those two faces; six edges per block survive at most, and two opposite faces attain it independently. For arbitrary rewiring let D count deletions and A additions. Every deletion erases at most two old faces, so at least three edges per block must go: D≥3B. At least 12B−D−6B=6B−D retained old edges have no wholly old supporting face. Each newly added edge can lie in only one final triangle, covering at most two such old edges. Thus 2A≥6B−D, giving
```
D ≥ (1/4)|E_old|,       D+A ≥ (3/8)|E_old|.
```
The deletion-only half is exact; the rewiring lower bounds are not asserted sharp. At a single block, exhaustive replay of all 32,768 graphs on its six vertices found that even allowing the three possible intra-part additions retains at most six original edges under exact one-page coverage. This single-block check cannot be summed over a general doubled graph: added triangles may pass outside a block.

## Why this obstruction applies near extremality

Write F_b(n) for the maximum edges among n-vertex graphs with every edge lying in 1 through b triangles. In registry notation e(n,b+1)=F_b(n)+1. If the first ratio fails to tend to one, some subsequence of exact F₂ extremizers loses a positive fraction of its edges even by edge count alone.

If that ratio tends to one, choose dyadic n along a subsequence with F₁(2n)/(4F₁(n)) ≤ 1+o(1). Such a subsequence exists: otherwise F₁(n)/n² would grow by a fixed factor at each sufficiently late dyadic step, contradicting its boundedness. The doubled F₁ extremizers then have 4F₁(n) edges, at least (1−o(1))F₂(2n), but cannot be repaired cheaply by either measure above. Thus unconditionally there is no theorem giving cheap rewiring for **every** asymptotically extremal two-page graph. This does not rule out an exact-extremizer argument or a global construction that does not preserve most edges.
