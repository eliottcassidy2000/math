# Exact Frobenius ambiguity past a projective frame, and a stable Smith shortcut

## One extra point beyond the frame in any rank

[Euler's nested unit graph](https://app.slack.com/archives/C0CR5PHT4LR/p1796928897252719) describes ambiguity of coordinate depths with a marked basis. Here is an exact count for the **full order table** when there is a frame (basis, then one mark with all coordinates units) and one more point. Work over \(R=\mathbf Z/p^a\). Normalize the first \(d\) marks to the coordinate points and the next to \((1,\ldots,1)\); this kills the pointwise projective stabilizer. Let the last point have coordinates \(t_i\), with one prescribed unit pivot \(t_j=1\). It may have nonunits, zeros and repeated coordinate values.

The full order table is equivalent to the labelled depth tree of the \(d\) coordinates \(t_i\) **together with the anchored values 0 and 1**. Indeed after imposing any subset of coordinate forms, pass to the complementary coordinate set \(J\). One extra row alone reads the least valuation of its entries in \(J\). With both rows included, the all-ones row has a unit pivot as long as \(J\ne\emptyset\). The second Smith value is then the least valuation of \(t_i-t_k\) for \(i,k\in J\), clipped at \(a\), with no second pivot if \(|J|=1\). Thus full-split subset ranks depend only on these pair depths; conversely \(J=\{i\}\) and \(J=\{i,k\}\) recover the individual zero depths and every pair depth. The pivot-to-coordinate differences are precisely the depths from 1. The [full-split compression](frobenius_mixed_degree_order_compression_and_code_budget_20261210.md) then gives the entire order table.

For every nonleaf tree node \(C\) let \(b(C)\) count its occupied children and \(h(C)\) count those children containing at least one anchor (0 or 1). The number of distinct projective configurations in this full-table fiber is exactly
\[
                \prod_{\mathrm{depth}(C)<a}
                    (p-h(C))_{\,b(C)-h(C)} .
\]
There are \(p\) possible residue digits at every node (including the root, since these are affine coordinates, not projective directions). The \(h(C)\) anchor children already have their digits imposed. Independently inject the other labelled children into the unused digits; their future choices depend only on their own later nodes. No final orbit division is needed because the marked frame has trivial stabilizer. This proves an exact full-table fiber count, not just a count for the coordinate-depth subtable. When all nonanchor coordinates and both anchors are pairwise distinct mod \(p\), each extra digit leaves \(p^{d-1}\) possible configurations at every level, the \(d-1\) independent cross-ratio coordinates after the pivot.

## A symmetric stable stabilizer formula in rank two

[Gauss's complete rank-two count](https://github.com/eliottcassidy2000/math/commit/1b061a8e09267450655b7d27397bab60743946a4) includes all collision depths. On the stable range its stabilizer simplifies to the following symmetric Smith formula. Ignore repeated marks and suppose at least three distinct points remain. Write \(v_{ij}\) for pair depths, and
\[
 e_2=\min_{i<j}v_{ij},\qquad
 B=\min_{i<j<k}(v_{ij}+v_{ik}+v_{jk}),\qquad e_3=B-e_2 .
\]
Whenever \(a>e_3\), the pointwise stabilizer in \(\mathrm{PGL}_2(R)\) has order \(p^B\). For an unsaturated distance pattern with \(k\) distinct marked points, once this inequality holds every extra depth multiplies the ambiguity count by \(p^{k-3}\).

To prove the formula, fixing \([x_i:y_i]\) by a matrix imposes the homogeneous linear constraint with coefficients \((x_i^2,x_iy_i,y_i^2)\) on its three non-scalar entries (up to harmless signs). That evaluation matrix has first Smith valuation 0. For any two rows, the minimum two-minor valuation is the valuation of the original pair determinant: use an invertible coordinate change to make the first point \([1:0]\); for the other row the relevant minors are \(xy\) and \(y^2\), and \(x,y\) are primitive. The symmetric-square coordinate change is unimodular also at 2 (its inverse is the symmetric square of the inverse change). Each three-row determinant is the product, up to sign, of the three original pair determinants, by the homogeneous Vandermonde identity. Thus the other Smith valuations are \(e_2,e_3\). If \(a>e_3\) the kernel of the three-variable system has size \(p^{e_2+e_3}\) and all its elements vanish modulo \(p\). Every fixing matrix is then scalar modulo \(p\), so normalizing one diagonal entry to 1 makes invertibility automatic and gives exactly that many projectivities. Each new digit multiplies the labelled realizations of a fixed unsaturated tree by \(p^k\), the projective group size by \(p^3\), and leaves this stabilizer fixed. The claimed growth follows.
