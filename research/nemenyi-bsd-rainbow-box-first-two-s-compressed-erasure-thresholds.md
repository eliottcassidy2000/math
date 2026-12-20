# Exact initial rainbow-box erasure hierarchy

For an integral rainbow box, the [Ferrers compression theorem](https://github.com/eliottcassidy2000/math/blob/359b8057dd494e7a7fea5abd53dceca83171b9de/research/heraclitus-bsd-rainbow-box-ferrers-worst-erasure-hierarchy.md) reduces maximal ambiguity to counting outer-face cells of a coordinate downset. Suppose the shortest side length is s≥2 and at least two axes have length s. For every 1≤q≤2s−1, the exact least number of erasures that can hide q independent marks is

```
d_q = s q − floor(q²/4).
```

For fields, “hide q” means erased nullity at least q. For a nontrivial finite abelian coefficient group A, the equivalent extremal size threshold is at least |A|^q possible completions. The same extremizing downset works over all A. For a 3×3×3 box this recovers the first five values 3,5,7,8,9 at once, without enumeration.

## Lower bound: intersections have a triangle-free witness graph

By compression it is enough to consider a downset D with at least q outer-face cells. At each of q distinct chosen outer cells choose one last coordinate and sweep it to zero. This gives q **distinct full axis lines** in D, each with at least s cells. At every point shared by m≥2 of these lines, connect those m lines by a star in a graph whose vertices are the q lines. Two different lines meet at most once, so the graph is simple. It has exactly the number of edges needed to account for repeated cells in the union: a point seen m times saves m−1 cells.

The graph is triangle-free. Three pairwise intersecting distinct axis lines must point along three different axes, and their three intersections must be the same point: off-axis coordinates agree in each pair and force concurrence. The three edges of a triangle would then have to occur in a single star, impossible. Mantel's bound gives at most floor(q²/4) repeated cells. For a short proof of the bound, in a triangle-free graph the two endpoint degrees sum to at most q along any edge. Summing gives ∑deg²≤q e and Cauchy–Schwarz gives 4e²/q≤∑deg².

## Attainment, and the geometry of equality

In a plane on two shortest axes, erase the first a full rows and first b full columns, with a=floor(q/2), b=ceil(q/2), and all other coordinates zero. The size is sq−ab. If a,b<s its outer-face count is exactly a+b. At q=2s−1 the union fills the plane, which has 2s−1 outer-face cells, so the same assertion still holds.

For q≥4, any optimal compressed set is such a balanced planar cross, up to choosing the two shortest axes (the full-plane endpoint may have multiple presentations). Indeed the equality graph in Mantel's theorem is complete bipartite with balanced parts. Every selected line must be shortest and their union must exhaust D. Any two from one part and two from the other give a 4-cycle. Consecutive intersections along this 4-cycle cannot coincide: if three successive lines meet at the same point, the fourth, meeting the first and third, must meet them at that point too, and a single star cannot contain a 4-cycle. Thus the 4-cycle is a closed walk in the grid with four nonzero axis-aligned segments. Each direction must appear at least twice for the vector displacements to sum to zero. Adjacent segments lie on different axes, so the two directions alternate. This forces parallel lines within each part. Their pairwise intersections place them all in one coordinate plane. The plane's other coordinates must be zero or down-closure would add an extra parallel copy of some cell. In that plane, down-closure forces the row and column segments to be initial, unless the plane is already full.

This is the many-mark counterpart to the [two-line cancellation at weight 2s−2](https://github.com/eliottcassidy2000/math/blob/f5df8d1771f9bc65f56b99449437749caa49e192/research/hadamard-bsd-integral-box-rigidity-first-two-weights.md). One linear combination can cancel the crossing cell; retaining two independent marks requires both full lines. The initial hierarchy instead measures how efficiently many *independent* directions can share cells. Its Ferrers compression relates to the older [Zeckendorf carry shapes](https://github.com/eliottcassidy2000/math/blob/ac2ffd6335c266d82cdcc047c9b797612531791f/05-knowledge/results/duck_zeckendorf_20260925.md), and its grid closure is a finite joint-comparison statement, not an arithmetic BSD height bound. The argument here does not give the hierarchy beyond the first full shortest plane.
