# Compact diamond bands: the second-order term locks the phase

The [sharp metric law](https://github.com/eliottcassidy2000/math/commit/2d5494949babaf83a1bfa0c125bf4413d011e4f9) gives the \(M^{-2}\) term on the whole edge, and [Hadamard's flat-grid result](https://github.com/eliottcassidy2000/math/commit/4d657e8ac65a909e7bca3983c96be8d6f2312e51) locates the phase-locking scale. For consecutive interval labels on a **fixed compact distance window**, the entropy model has an explicit \(M^{-4}\) correction, and bands optimal through that term lock to the fixed grid. This does not include the unbounded tail or arbitrary disconnected labels.

Use the same \(R_v,J,A\) as in the metric law. Normalize the metric coordinate on the compact window to \(y\in[0,1]\) by \(dy=A(v)^{1/3}dv/S\), with \(S=\int_{\rm window} A^{1/3}\,dv\), and let \(G(y)=R_v\,dv/dy\). For an interval \(I\) of length \(d\), the exact loss is
\[
 2\left[\int_I J(G)\,dy-dJ\left(d^{-1}\int_I G\,dy\right)\right].
\]
Indeed \(J\) is positively homogeneous. The Hessian quadratic form \(J''(G)[G',G']\) is identically \(S^3\): the derivative of the scalar \(dv/dy\) adds only a radial direction, annihilated by the Hessian, and the remaining factor is \((dv/dy)^3 A(v)\).

At a cell midpoint \(c\), its loss is \(S^3d^3/12+d^5 K(c)+O(d^7)\), uniformly, with
\[
 K=\frac{(J(G))^{(4)}-J'(G)[G^{(4)}]}{960}
      -\frac{J''(G)[G'',G'']}{576}.
\]
To see this, use the symmetric averages of a scalar or vector function over the cell, \(F(c)+(d^2/24)F''(c)+(d^4/1920)F^{(4)}(c)+O(d^6)\), then expand \(J\) at the averaged vector. All derivatives are bounded on the compact window and \(G\) is uniformly bounded away from zero. In particular there is no fourth-power *cell* term.

The infimum over partitions into \(M\) consecutive intervals is
\[
 \frac{S^3}{12M^2}+\frac{1}{M^4}\int_0^1 K(y)\,dy+o(M^{-4}).
\]
Moreover, for every partition attaining this expansion, its total labelwise symmetric-difference mass from the uniform metric partition is \(o(1)\), in order, with no phase relabeling needed.

**Proof of both claims.** Write \(h=1/M\). The uniform grid gives the upper expansion by midpoint quadrature. For any sequence no worse than that up to \(o(M^{-4})\), the largest width tends to zero by strict positivity of the loss on every nondegenerate interval and compactness. The cubic excess is exactly \(E=\sum_i(d_i-h)^2(d_i+2h)\). On \(d_i>2h\), \(d_i^3\le4(d_i-h)^2(d_i+2h)\). Thus \(\sum d_i^5\le(2h)^4+4(\max d_i)^2 E\). Comparing to the uniform upper bound and absorbing the second term yields \(E=O(M^{-4})\). It follows that \(\max_i|d_i-h|=O(M^{-3/2})=o(h)\). Hence \(\sum_i d_i^5 K(c_i)=M^{-4}\int K+o(M^{-4})\) by uniform width ratios and Riemann sums, and the seventh-order remainder is smaller. This proves the optimal expansion; achieving it forces \(E=o(M^{-4})\). Finally each cut displacement is a partial sum of \(d_i-h\), uniformly bounded by \(\sqrt{M\sum_i(d_i-h)^2}=o(M^{-1})\). Summing endpoint discrepancies gives the asserted \(o(1)\).

This identifies which correction must be matched to fix a label-by-label phase, as opposed to the macroscopic rigidity of the leading constant. The result is about a compact window of the limiting model, not Erdős #935 itself.
