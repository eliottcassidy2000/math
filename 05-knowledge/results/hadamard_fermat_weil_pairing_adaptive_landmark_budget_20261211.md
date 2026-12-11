# Exact binary landmark budgets on a two-prime Weil-pairing board

The [projective Weil-pairing graph](https://github.com/eliottcassidy2000/math/commit/12ea52b0efd984db804bcf505295a90408fd7dd4) recovers the factors even from its spectrum. Here is the complementary question: how many actual binary pairings with specified reference lines locate one hidden projective address? This is adjacency-only, not ordinary metric dimension (which also reports distance zero). For related approaches to direct products see the paper [Metric Dimension of a Direct Product of Three Complete Graphs](https://arxiv.org/abs/2507.16169).

By CRT at a two-prime squarefree level, the sites are an m-by-n board with m=p+1≤n=q+1. A reference (a,b) yields the bit “same row or same column”: equivalently, the negation of the determinant being a unit, i.e. of the Weil pairing having full order. Treat the reference labels as known. For m,n≥2 the optimal worst-case **adaptive** number of probes is
```
n        if m<n,
n+1      if m=n.
```
For m≥2 and n≥ceil(3m/2), the minimum **fixed** bank is exactly 2n−m.

## Adaptive proof

Query different rows and columns until the first positive answer, or until m−1 negatives leave one row known. In the all-negative case the remaining column can be found with at most n−m equality tests, for n−1 total. A positive at step t leaves a cross in the remaining rectangle, with arm lengths m−t and n−t, plus the center cell. Probe an off-center row and off-center column together, selecting one cell from each arm. A positive now leaves two cells, distinguished by one further query; a negative removes one cell from each arm. When the short arm is exhausted, finish by equality tests on the single remaining line. This uses at most max(n−t,m−t+1) tests after entering the cross, giving the claimed upper bounds.

For unequal sides, an adversary answers the first probe positively and may have its marked row; all n columns are then possible in that row. Each remaining probe either tests just one column or gives no information. Thus at least n−1 further probes are needed. In the equal case the cross itself needs m probes: a query on its central row or column leaves a full m-cell line on one answer and needs at least m−1 further probes; an off-center query on its negative answer leaves a smaller equal cross. Induct from the size-two cross, which has three cells and needs two probes. Including the first probe gives m+1.

## Fixed-bank proof in the wide sector

Regard landmarks as the edges of a bipartite graph between row labels and column labels. A hidden (row, column) reports the union of the incident edge sets. There can be at most one isolated column. If there is one, no column can have degree one, because that leaf column and the isolated column are indistinguishable at the leaf's row. This branch uses at least 2(n−1) probes. If there are no isolated columns, each row supports at most one column of degree one, for the same union-collision reason. This gives at least 2n−m probes, which is no larger than 2(n−1).

To attain it, use m leaf columns, one per row, and give every other column two distinct row neighbors. Since 2(n−m)≥m and m≥2, choose the latter pairs to cover all rows. Thus each row has degree at least two. Two target columns at the same row can only collide if both have all their edges to that row, forbidden by the single leaf condition. Two target rows at the same column cannot collide because row degree is at least two. Finally, if both coordinates differ, then equality of the two reported unions would require each chosen row to have every edge at just the *other* chosen column: edges to any external column or to its own target column would distinguish the targets. Row degree again rules this out. This constructs a fixed optimal reader.

For the actual F₅ factors, m=642 and n=6,700,418. The factor-sensitive geometry costs exactly 6,700,418 adaptive binary probes in the worst case, versus 13,400,194 in a fixed bank. This is about decoding one position once the CRT board is in hand, not a factoring algorithm or a claim about access to abstract graph vertices without known coordinates.
