# Pinned Recamán seam labels can retain their balancing weights too

The [overlapping-anchor theorem](https://github.com/eliottcassidy2000/math/blob/c53143c6b64cd16e3f12f0ceb47adff14ed0ebd8/research/nemenyi-recaman-many-erasure-overlapping-anchor-threshold.md) extends prescribed moment-curve *directions* to a sharp-field matching bank. The following gives an exact improvement in its nine-layer example: with three erasures and six pinned edges outside the seven-vertex core, **every choice of nonzero pinned weights admits completion if and only if neither outside vertex is incident with more than four pins**, even when the unspecified directions may be chosen after the weights are given. This concerns the geometric weights in the circulation, not the old labels or the simulation's machine state.

## From rank to nonzero affine completion

Fix the distinct projective directions, all t-wise independent, made by the anchor construction. For each oriented edge take the column in the vector divergence map that adds its direction at its head and subtracts at its tail. View the output in the sum-zero space, of dimension t(h−1). A tuple of potentials annihilates this map exactly when the difference across each edge is perpendicular to that edge's direction; the trivial annihilator on the sum-zero space corresponds to constant potentials.

Let P be the set of pinned edges and F its complement. If the divergence columns on F still have full rank after deleting *any one* free edge, arbitrary prescribed weights on P give an affine solution space of dimension |F|−t(h−1). Every coordinate on F varies on that affine space, since a full-rank map without that coordinate can offset any changes to it. Thus the affine set of completions with nonzero every free coordinate has size at least
```
p^(|F|−t(h−1)) · (1−|F|/p).
```
In particular it is nonempty for p>|F|, as holds in the sharp-field cases here. This upgrades the one-deletion test from homogeneous balancing to arbitrary affine prescribed weights.

The pinned edges avoid the induced core. Even losing one edge there leaves an intact rigid anchor, so the whole core has the same potential: a vertex in the core but outside that anchor has at least 2t−1 edges into it and any t of their directions suffice. Outside the core a simple sufficient condition is therefore: each vertex has at least t+1 unpinned edges into the core. At t=5, h=14, core size 12, this proves all six pinned matching labels in the overlapping-anchor example can also carry arbitrary nonzero weights: each outside vertex has at least six free edges to the core.

## Sharp nine-layer test

Here t=3, h=9, the core has seven vertices, and the other vertices are u and v. Pin six edges outside the core. Suppose the pinned degree of each outside vertex is at most four. After deleting an additional free edge, the core is rigid as above. An outside vertex with three surviving free links to the core is fixed too.

If u has fewer than three surviving links, it has exactly two: four of its core links were pinned and the extra deletion was also one of its core links. Then uv was not pinned (else u would have pinned degree five), so it survives. The other outside vertex v has at most two pins since four were spent at u, and no additional deletion hits its core links. Thus v is fixed by the core, and the edge uv supplies the third independent direction at u. The same argument with u and v reversed proves full rank after any one deletion. With |F|=30, h=9, t=3, the number of nonzero completions is at least p³(1−30/p).

For necessity, a vertex with at least five pins has at most three free incident edges. On the pinned directions at that vertex choose nonzero weights with **zero** signed divergence. This is always possible using just the prescribed directions: their local 3×5 or 3×6 matrix retains rank three after deleting any one column, so every coordinate is nonzero somewhere on its kernel. The union bound over at most six coordinate hyperplanes gives a vector nonzero everywhere since p>6. Now *whatever* distinct directions are assigned to the at most three free edges, their columns are independent. Their divergence must be zero and forces all their weights to be zero. Thus the necessity holds even when all unpinned directions can be chosen anew after the pinned weights have been supplied. The obstruction depends only on the pinned directions.

The result protects the marked Recamán normalizer readout. It does not make the reset an ordinary automorphism step.
