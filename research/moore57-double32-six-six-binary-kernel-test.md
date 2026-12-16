# A six-six sign split forces a nonconstant binary kernel vector

In [the paired-simple-sign setting](https://github.com/eliottcassidy2000/math/blob/de9e740cab7bb39a52f221c837846f6e27bda541/research/moore57-four-plus24-sign-mode-pinned-residual-blocks.md), let X be the 4-by-4 permutation block array, A and B the cubic deficiency adjacencies on its 32-vertex shores, and w_A,w_B the two integer transported sign vectors. They are fiberwise centered and take values ±1,±3. Write u_A=(w_A−1)/2 mod 2, u_B=(w_B−1)/2 mod 2. Retain the original comparison signs rather than just the absolute values.

In the six-six case c=0, the following are necessary over F₂:
```
X u_B=0,   X^T u_A=0,
(A+I)u_A=(λ−3)/2 · 1,   (B+I)u_B=(λ−3)/2 · 1.
```
Moreover u_A and u_B have even parity on *each* of their four fibers, and neither is fiber-constant. In particular X has binary rank **at most 28**, whereas the block-row constraints alone only give rank ≤29. This is a rejection criterion before fitting the actual triple partitions, not a proof of disconnection.

Indeed X has degree four; divide Xw_B=0 by two after writing w_B=1+2u'_B over the integers, then reduce mod two. On the cubic side perform the same step in Bw_B=λw_B, using B1=3·1 and λ odd. A fiber of size eight has sum of w zero, so its sum of u'_B is −4. If u_B were constant on a fiber, its w entries would all be congruent to 1 or all to −1 mod four. Among ±1,±3, either class forces precisely two magnitude-three entries in a zero-sum fiber. Constancy on all fibers would force eight magnitude-three entries total, whereas c=0 forces 14 at +1 and 20 at −1. The three-dimensional even-sum space of fiber-constant binary vectors is always killed by X, since every row picks one entry per fiber. This gives an independent fourth vector. The same reasoning works on the transpose.

In the c=2 case the initial equations become Xu_B=X^Tu_A=1. Adding the indicator of a single fiber on the respective side restores the homogeneous X equations (and toggles the cubic right sides). At λ=+1 the two magnitude-three entries still give a vector independent of the fiber-constant kernel, so the same rank bound holds there. At λ=−1 the count is eight and no such independence follows from this argument alone.

An implementable screen is thus to solve the displayed affine equations jointly with the four even-parity rows and then reject if their solution set has no vector outside the fiber-constant space. It is stricter than checking the binary rank alone and retains enough data to test a proposed six-six footprint without a 24-word realization.
