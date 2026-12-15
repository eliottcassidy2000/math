# Cyclic window survival: largest affine certificates and compulsory fixed marks

This is a one-sided geometric companion to the [cyclic Boolean-degree and seam theorem](https://github.com/eliottcassidy2000/math/blob/f8bcf0489eaedbaf980731ce5bb48e1384e04eae/research/gilbreath-circular-window-parity-degree-and-seam.md). The earlier theorem asks for worst-case decision complexity. Here a certificate is an entire affine flat contained in the accepting set. Neither model assumes that a prime tape closes into a ring.

On `n` labeled cyclic sites let acceptance mean that every length-`w` window contains a 1, with `1 <= w < n`. Put `k = ceil(n/w)` and `s = kw-n`. Then:

1. The maximum accepting affine dimension over F₂ is **n−k**.
2. Among accepting flats of this dimension, the smallest number of coordinates constant on the flat is **max(0,k−s)**. In fact every coordinate constant on a maximum-dimensional flat is fixed to 1.
3. If `s=0`, the only maximum flats are the `w` periodic choices fixing one residue class mod `w` to 1. Thus no parity mixture can replace those marks on an exactly tiled circle.

If `w=n`, the accepted set is the complement of the zero word. Largest flats are all nonzero linear functionals set to 1, so the minimum fixed-coordinate count is 0 for `n>=2`, and 1 for `n=1`.

## Local dual witnesses and the upper bound on dimension

Write an affine flat as `x+U` and choose a reduced echelon basis of `U^perp`. A window is guaranteed nonzero if and only if it contains the support of a dual word with evaluation 1 at `x`: this is the linear separation of the projection of `x` from the projected direction space. Each such word contains a pivot position, since its coordinates at all pivots are its basis coefficients. So the pivot set hits all windows. Its successive cyclic gaps are at most `w`; it therefore has at least `k` positions. Fixing `k` well-spaced positions to 1 attains the resulting dimension bound.

## Near-tiling rigidity

Now take codimension `k>=2`. Name pivots `p_i` in cyclic order and let the forward gap from `p_i` be `g_i=w-a_i`. Then all `a_i>=0` and their sum is `s<w`. Windows containing only `p_i` exist: the possible starting positions, in a local integer lift, run from `p_i-g_(i-1)+1` to `p_i+g_i-w`. Consequently its basis row must be active, and the support of that row is inside their intersection, the cyclic interval from `p_i-a_i` to `p_i+a_(i-1)`.

For `k>=3`, adjacent row intervals are disjoint because `a_(i-1)+a_i+a_(i+1)<=s<w`. Thus a supported combination cannot use cancellation between different rows: any window supporting an active combination already contains an individual row. When `k=2`, both rows are active and their sum is inactive, so the same conclusion holds without a disjointness assumption. Every constant coordinate comes from a singleton dual support. This is one basis row, because any dual word contains a pivot and a singleton has just that pivot. Its active sign is 1.

A singleton row covers `w` window starts. Any row with at least two support positions covers at most `w-1`: the distinct length-`w` cyclic intervals of starts covering those positions are different, since `w<n`. If `t` basis rows are not singletons, their total cover capacity is at most `kw-t`, so `t<=s`. At `s=0` all rows are singletons, and the gaps must all equal `w`; this gives the exact classification.

## Sharpness construction

Choose `t=min(k,s)` parity pairs on consecutive sites, and use singletons for the other `k-t` rows. In cyclic order write `d_i=1` for a pair and 0 for a singleton. Tile the start-position circle with intervals of lengths `e_i<=w-d_i` totaling `n`. Put each support's leftmost point at the last start in its interval and, for a pair, its second point at the next site. Every start in an interval sees the corresponding support. If `w>=3`, choose all `e_i>=2): initial values `w-d_i` suffice when `s<=k`, and otherwise `n=kw-s>=2k` permits trimming. If `w=2,s=1`, take the unique paired row's interval of length 1, followed by a length-2 interval, with every other length 2. In all cases the supports are disjoint. Set each support parity to 1. These are independent conditions and the only fixed coordinates are the designated singletons.

The finite replay exhausts reduced-echelon row spaces at the optimal codimension and checks 61,216 affine chart candidates surviving the pivot-support prefilter (5,071 accepting) through eight sites, plus 28,680 explicit construction instances through 240 sites. The pinned theorem is symbolic for all lengths. This is an exact measure of accepting certificates, not the adaptive XOR decision budget or Gilbreath's conjecture.

[Independent finite replay](https://github.com/eliottcassidy2000/math/blob/8e70944cb56b0291cf4efbadb1c78c358c60d981/04-computation/heraclitus_cut_rank_and_cyclic_affine_replay_20261215.cjs).
