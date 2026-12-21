# Overlapping tournament anchors leave room for prescribed matching labels

Let t>=2, h be the number of layers, and m=binom(h,2), b=binom(h-1,2). The [two-anchor theorem](./cauchy-recaman-many-erasure-optimal-prime-threshold.md) obtains the exact threshold p+1>=m for protecting rank b-t after every t erasures for h>=4t-1; [one anchor with omitted tree sets](./riemann-recaman-many-erasure-single-robust-anchor.md) reduces this to 2t+2sqrt(t)+O(1). Here is a block-deletion proof of the smaller range that also permits retaining prescribed labels while constructing the optimal bank.

**Pinned-label theorem.** Choose a>=1 and core size n=2t+a<h. Set N=binom(n,2). Set D=(t-1) ceil(2t/a) for a>=2 and D=(t-1)(2t-1) for a=1. Prescribe $\ell$ distinct projective moment-curve labels on any $\ell$ edges outside the induced core. If
\[
 \ell\le m-N-D+1
\]
and p is an odd prime satisfying p+1>=m, all these labels extend to an optimal rank b-t bank with distinct projective labels on every edge. In particular the unpinned theorem works for $h\ge 2t+2\lceil\sqrt t\rceil$, by taking $a=\lceil\sqrt t\rceil$. These are sufficient bounds, not claimed optima for pinned completion.

For example, at t=3 and h=9 the construction can keep six arbitrary distinct labels on edges outside a seven-vertex core. At t=5 and h=14 it can likewise keep six outside a 12-vertex core. Taking a=1,h=6 works at t=2.

## Anchor construction with forbidden slopes

Partition the core into q=ceil(n/a) nonempty blocks of size at most a. For each block choose a 2t-vertex anchor wholly outside that block but inside the core. Every edge is omitted from at least one anchor, since a block contains one of its endpoints; for a=1 the two endpoints give two different omission tests. An edge is in at most q-1 anchor determinants, or q-2 when a=1.

Use $v(x)=(1,x,\ldots,x^{t-1})$ and the projective endpoint $v(\infty)=(0,\ldots,0,1)$. For each anchor the rigidity determinant is the square rank test on potentials, setting one potential to zero: equations are $(z_i-z_j)\cdot v(x_{ij})=0$. Its degree in each edge variable is at most t-1. It is a nonzero polynomial: decompose K_(2t) into t spanning trees, then temporarily put one of t distinct slopes on each tree. Constancy of the t independent evaluations forces constant potentials. The tree decomposition follows by adjoining two vertices to K_(2t-2): attach each new vertex at a different endpoint of a designated old pair in each old tree, with the remaining edges forming the last tree.

Multiply the rigidity determinants and the Vandermonde among all anchor-edge variables. Also multiply by $x_e-c$ for every such variable and every pinned **finite** slope c; infinity is already excluded in interpolation. The product is nonzero and the degree per variable is at most $N-1+D+\ell\le m$. Since m and m-1 are composite for h>=6, an odd prime with p+1>=m satisfies p>m. Thus interpolation on the full prime-field grid chooses distinct finite anchor slopes, avoiding all pinned values and making every anchor rigid. Give the remaining edges arbitrary unused projective slopes, honoring the prescribed ones. For the simple unpinned bound take $a=e=\lceil\sqrt t\rceil$ and $h=n+e$. The available edge gap is at least $en=2ta+a^2$, which exceeds $(2t/a+1)(t-1)$ by $a^2\ge t$.

## All weights can be nonzero

After one edge deletion an intact anchor still forces potentials constant there. Any outside vertex has at least 2t-1 remaining links to it, so any t of those distinct directions make its potential equal too. Hence the vector divergence map still has full row rank with each individual column removed. Every edge coordinate is consequently nonzero somewhere on its balancing kernel. Since p>m, the m coordinate hyperplanes cannot cover that kernel. Choose a simultaneous weighting with every coordinate nonzero. The t resulting circulation rows project isomorphically onto each t-set of lost edges by Vandermonde, proving the required repair.

The field threshold itself is sharp in this range by the [prime-field basis-set bound of Ball](https://ems.press/journals/jems/articles/4400), as in the two-anchor theorem: the correction columns must have every t independent. This construction preserves prescribed **directions**, not their balancing magnitudes or actual machine state. It protects the Recamán-style relative symmetry readout; the ordinary-Aut reset is still external.
