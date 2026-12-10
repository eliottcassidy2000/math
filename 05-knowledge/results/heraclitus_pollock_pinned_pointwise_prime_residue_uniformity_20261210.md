# Pinned Pollock repairs mix at every prime center in a larger subquadratic window

December 10, 2026. Complements [the near-\(2/3\) threshold for almost every prime center](https://github.com/eliottcassidy2000/math/commit/6939d4a2): mixing at a worse window size is uniform in the choice of prime center. This is for the **representation-weighted** law, not the distinct-repair law at every prime.

Let \(P\) be any odd prime, \(F(u)=(u^3-u)/6\), and sample uniformly from unordered representations
\[
 5F(P)+D=\sum_{i=1}^5 F(u_i),\qquad
 \sum_i u_i=5P,\quad P\in\{u_i\},\quad 0<D\le PW,
\]
with all indices distinct. If \(W\ge P^{11/12+\eta}\) for fixed \(\eta>0\) and \(W=o(P)\), the distribution of \(D\bmod P\) tends to uniform in total variation **at every prime**, with no exceptional set. It also tends to uniform when conditioned on the rescaled deviation vector lying in any fixed positive-volume subregion of the ball with piecewise smooth boundary (use a specified ordering of the four unpinned indices for such conditioning). Neither statement implies exact support everywhere.

## A pointwise bound on a box

For three intervals modulo \(P\) of comparable lengths \(H<P\), avoid the zero residue and choose their entries independently and uniformly. Write \(S_i(\chi)\) for the character sum on interval \(i\). For \(X\) the product of the three entries, Parseval on \(\mathbf F_P^\times\) and Cauchy–Schwarz give
\[
 \|\mathcal L(X)-U_{\mathbf F_P^\times}\|_{\rm TV}^2
 \le \frac{1}{4\prod_i |I_i|^2}
                 \sum_{\chi\ne1}|S_1(\chi)S_2(\chi)S_3(\chi)|^2.
\]
Use [Burgess's second-parameter bound](https://doi.org/10.1112/plms/s3-13.1.524) on the first interval, \(\max |S_1|^2\ll_\epsilon H P^{3/8+\epsilon}\). Use [Ayyad–Cochrane–Zheng's fourth moments](https://doi.org/10.1006/jnth.1996.0105) on the other two: \(\sum_{\chi\ne1}|S_i|^4\ll P H^2\log^2 P\) for arbitrary interval positions. Cauchy–Schwarz then gives
\[
 \|\mathcal L(X)-U_{\mathbf F_P^\times}\|_{\rm TV}
 \ll_\epsilon P^{11/16+\epsilon}H^{-3/2}\log P .
\]
This also holds for boxes cut into specified coordinate parities. Each parity class in an integer interval is a progression of step 2; division by 2 in \(\mathbf F_P\) makes it an interval of comparable length, and multiplying the product by a fixed unit does not change its distance to uniform. An interval crossing the zero residue can instead be left intact in character sums (Dirichlet characters are zero there), with the count of sampled entries corrected by one; the fourth moment is applied to the original interval. Uniformity on \(\mathbf F_P^\times\) is within \(1/P\) of uniformity on \(\mathbf F_P\).

## Transfer to the actual repair law

Use the [pinned three-square coordinates](https://github.com/eliottcassidy2000/math/commit/6939d4a2):
\(x=d_1+d_2,\ y=d_1+d_3,\ z=d_1+d_4\) for the four unpinned deviations. The map is a bijection to \(x+y+z\) even, and
\[
              2D=P(x^2+y^2+z^2)+xyz.
\]
Set \(R=\sqrt W\). The common ball of radius \(\sqrt{2}R\) differs from the exact repair window in \(O(R^2)\) lattice points: the cubic term perturbs the squared-radius cutoff by \(O(R^3/P)\), changing the radius by \(O(R^2/P)=O(1)\) when \(W=o(P)\). Positivity and the coordinate bound used here follow from the cubic expansion on the zero-sum deviations, or the fixed-center sandwich in the linked pinned count. Equal-index hyperplanes and zero coordinate planes each discard \(O(R^2)\) points. The five valid indices are positive for large \(P\) since the deviations are \(O(R)=o(P)\). Passing from ordered distinct deviations to unordered representations multiplies every multiplicity by the same factor \(1/24\); alternatively intersect the ball with a fixed chamber and keep its bounding hyperplanes among the discarded boundary cells.

Grid the ball, or a fixed positive-volume subregion, by axis-parallel boxes of side \(H\asymp R/B\), for \(1\ll B\ll R\). Retain only boxes wholly inside the region. The omitted fraction is \(O(1/B+1/R)\) by the boundary tube bound; it is uniform in \(P\). The parity lattice in each box splits into four Cartesian products of coordinate parities. Apply the interval estimate to each and average. This proves the quantitative bound
\[
 O_\epsilon\!\left(B^{-1}+R^{-1}+P^{-1}+
    B^{3/2}P^{11/16+\epsilon}W^{-3/4}\log P\right)
\]
for the distance of the repaired residue law to uniform. The constants for a conditional region also depend on its volume and boundary. At \(W\ge P^{11/12+\eta}\), choose \(\epsilon\) and then a slowly growing power \(B\) of \(P\) so all terms tend to zero. The reduction uses \(\mathbf F_P^\times\) only in the box estimate; multiplication by \(1/2\) finally gives \(D\bmod P\) without changing the uniform target.

The prime average in the earlier large sieve argument remains essential for its sharper window and for its known deduplication bound. The pointwise argument is instead a conditional spatial mixing statement for the original representation measure.
