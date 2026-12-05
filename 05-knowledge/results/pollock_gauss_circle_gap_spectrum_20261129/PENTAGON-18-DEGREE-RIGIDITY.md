# The sharp 18-degree pentagon distortion and its equality constraints

This sharpens the [regular packing and exact six-pentagon deformation](CROSSINGS-PENTAGON-SANDWICH.md). Distortion here means the maximum of \(|\theta-108^\circ|\) over **all** tile corners. Only finite tilings by strictly convex pentagons are considered.

## The sharp global threshold and a topological census

Every nontrivial such tiling of a regular pentagon has a corner of at most \(90^\circ\), by the straight-side obstruction in the previous note. Thus the distortion is at least \(18^\circ\). Equality is attained by the equal-area concentric hub and five rim tiles. For outer circumradius 1, the hub has circumradius \(1/\sqrt6\); its vertices lie on the rays to the side midpoints. The rim angles are \(108^\circ,90^\circ,126^\circ,126^\circ,90^\circ\), and the hub angles are all \(108^\circ\).

There is also a necessary census at equality **without assuming that layout**. Consider an extremal tiling by \(F\) pentagons, with angles all in \([90^\circ,126^\circ]\). Let \(B\) be the number of new boundary joints, \(T\) the number of interior T-junctions, \(J_3\) the number of interior genuine three-corner junctions, and \(J_4\) the number of interior four-corner junctions. Suppress any artificially inserted points with no corner. An outer polygon vertex belongs to a single tile corner; a new boundary joint has two right angles; a T-junction has two right angles and one flat tile edge; a genuine four-corner junction has four right angles. A genuine three-corner junction cannot contain a right angle because \(90+126+126<360\). These exhaust the local possibilities.

Euler's disk relation with the degree sum gives \(B+T+J_3+2J_4=2(F-1)\). Counting tile corners gives \(5F=5+2B+2T+3J_3+4J_4\). Subtract twice the first relation to get
\[
J_3=F-1,\qquad B+T+2J_4=F-1.
\]
Hence there are exactly \(2F-2\) right-angle corners. No tile can have three right angles, since the other two cannot add enough to reach \(540^\circ\). Therefore the right-angle counts of the tiles are either one zero and all others two, or two ones and all others two. For six tiles this forces five genuine interior triple junctions and ten right-angle corners. It is not a classification of all feasible layouts.

## Equality in the marked equal-area layout

Assume the contact topology consists of one interior pentagonal hub, one rim pentagon at each outer corner, and one seam from each hub vertex to an interior point of the corresponding outer side. At distortion 18° the seams must be perpendicular to the outside sides because the two boundary angles are both \(90^\circ\). Each hub vertex is a triple joint, so its angle is at least \(360^\circ-2\cdot126^\circ=108^\circ\). The five hub angles sum to \(540^\circ\), forcing equality all around, and both rim angles there are exactly \(126^\circ\). With the marked seams fixed perpendicular, these angles fix the directions of the hub edges. Thus only the five hub support distances can vary.

Write \(\theta=36^\circ,\ c=\cos\theta,\ s=\sin\theta\), and \(h_i\) for the support in the direction of the \(i\)-th outer vertex. The hub edge lengths \(l_i\) and perpendicular seam lengths \(L_i\) are affine in the supports:
\[
l_i=\frac{h_{i-1}+h_{i+1}-2\cos(2\theta)h_i}{\sin(2\theta)},\qquad
L_i=c-\frac{h_i+h_{i+1}}{2c}.
\]
Intersect adjacent support lines and resolve along and perpendicular to the marked side to get these formulas. Let \(A_i\) be the rim areas. Moving the \(i\)-th hub support by \(u_i\) removes a first-order strip of area \(l_i u_i\) from that rim. The adjacent seam slides sideways by \((u_{i+1}-u_i)/(2s)\), exchanging a strip between rims. Thus
\[
(DA\cdot u)_i=-l_i u_i+
 \frac{L_{i-1}(u_{i-1}-u_i)+L_i(u_{i+1}-u_i)}{2s}.
\]
The derivative is the negative of a positive diagonal plus a positive weighted five-cycle Laplacian; its quadratic form is strictly negative on each nonzero \(u\). Along straight support interpolation between two valid configurations, edge and seam lengths remain positive by affinity. The area formula is polynomial in the supports, so integrating the quadratic form proves injectivity even without assuming a priori that the full class is convex. Therefore **the only equal-area solution at 18° in the marked layout has the regular hub**.

Quantitatively, for two such support vectors the rim area difference has sup norm at least \(\min_i(l_i+l_i')/2\) times the sup norm of the support difference: select a coordinate of maximal absolute difference, arrange it positive by interchanging the two vectors, and integrate that coordinate of the displayed derivative. The neighboring differences only make that coordinate more negative. At the concentric solution the derivative is a circulant with eigenvalues \(-l-(L/(2s))(2-2\cos(2\pi k/5))\), where \(l=2s/\sqrt6\), \(L=c-1/\sqrt6\). The two nonconstant eigenvalue pairs retain the golden pentagon phases. Sliding the outside endpoints alone has rank four (a cycle difference); varying the hub supports at fixed angle threshold adds the diagonal and gives rank five.

The earlier all-irregular equal-area perturbations can approach 18° arbitrarily closely, and in this marked layout cannot attain it. This does not rule out a different contact topology attaining the threshold with all six tiles irregular.

For a distinct interpretation of self-replication, [Hertel and Richter](https://doi.org/10.1007/s00022-010-0054-y) distinguish convex pentagons that can dissect into affine copies of themselves from those that cannot. Affine copies may change angles, so that question is separate from the convex similar-copy problem.
