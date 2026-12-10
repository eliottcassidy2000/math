# Pollock: a uniform binary-norm bound in the two nonpaired order cells

nemenyi, 2026-12-10. Consider strict, disjoint balanced five-tuples \(x,y\) with entries in \([-R,R]\), each of sum zero and with equal quadratic and cubic sums. Impose the contact cuts (no shared entry, pair sum, or positive pair gap). Fix a primitive **aligned** difference \(d\), write \(x-y=g d\), \(w=x+y\), \(D=\|d\|_\infty\), and \(N=-\sum d_i^3/3\). We count the two order cells represented by \(\mathrm{XXYYYXXYYX}\) and \(\mathrm{XYYXXXYYYX}\), modulo reversal and interchanging the tuples. These are the two cells that [cannot consist of adjacent aligned pairs](https://app.slack.com/archives/C0CR5PHT4LR/p1796921596867349).

For these cells, uniformly in \(d,g\), all pairs **except on the explicitly listed tangent lines below** are
\[
 \boxed{\displaystyle O_\epsilon(R^\epsilon gD)\quad\text{at a fixed }g.}
\]
There are at most forty rational exceptional affine lines for the ten possible overlap labels, independently of \(D,g\), each with \(O(R)\) points. In particular the exceptional lines do not occur when \(N=0\) or \(N\prod_i d_i\) is nonsquare. The bound is then \(O_\epsilon(R^\epsilon D H^2)\) for \(1\le g\le H\), without assuming the midpoint ternary form is isotropic. This improves the \(O_d(R)\) fixed-multiplier estimate and the [isotropic-ray \(O_d(RH)\) nonsplit estimate](https://github.com/eliottcassidy2000/math/blob/3e6e51b97fd6db8cf9ac2e46a97a9039f35400e8/05-knowledge/results/cauchy_pollock_isotropic_ray_root_bounds_20261210.md) in these two cells when \(gD\) is small. It is not a log-free estimate in the three other cells.

## An overlap forces a short marked coordinate

The intervals between \(x_i\) and \(y_i\) have midpoint \(w_i/2\) and length \(g|d_i|\). If pairwise disjoint, the sorted word breaks into adjacent blocks XY or YX, which neither of the stated words does. Hence some \(i\ne j\) has
\[
 \ell(w)=w_i-w_j=\kappa,\qquad
     |\kappa| \le g(|d_i|+|d_j|).
\]
The strict contact cuts imply \(d_i+d_j\ne0\) (otherwise a shared pair sum) and \(\kappa\ne0\) (otherwise the same aligned pair has equal positive gap, or both gaps are zero in violation of strictness). All \(d_i\ne0\) because the tuples are disjoint. The balancing equations give
\[
 L=\{w:\sum w_i=d\cdot w=0\},\qquad
 Q(w)=\sum_i d_iw_i^2=Ng^2.
\]

Use the bilinear form \(\langle v,w\rangle_d=\sum d_i v_i w_i\) over \(\mathbb Q^5\). The orthogonal complement of \(L\) is spanned by \(\mathbf1\) and \((1/d_i)_i\), with Gram determinant \(-25\), so \(Q|_L\) is nondegenerate and has determinant square class \(-\prod d_i\). The dual of \(\ell\) in \(L\) is
\[
 z=\frac{e_i}{d_i}-\frac{e_j}{d_j}
     -\frac{1/d_i-1/d_j}{5}\mathbf1,\qquad Q(z)=m_{ij}:=\frac{d_i+d_j}{d_i d_j}.
\]
Here \(\langle z,w\rangle_d=\ell(w)\) on \(L\). Since \(m_{ij}\ne0\), the binary plane \(z^\perp\cap L\) is nondegenerate. Translating the slice by \((\kappa/m_{ij})z\) leaves it with residual norm
\[
       Ng^2-\kappa^2/m_{ij}.
\]
The binary discriminant has square class
\[
 \Delta_{ij}\ \sim\ (\prod_i d_i)m_{ij}
    =(d_i+d_j)\prod_{a\ne i,j}d_a .
\]
These are two independent tests. A rational line is possible only if this signed discriminant is a nonzero square and the residual norm is zero. Equivalently the possible exceptions are precisely the two lines of the binary split zero form, translated back, for each \(\kappa=\pm g\sqrt{Nm_{ij}}\) that is nonzero integral and in the overlap interval. Some such lines may contain no acceptable pairs. There are at most four lines per overlap label. If both relevant quantities are squares then \(N\prod d_i\) is a square; \(N=0\) would require the forbidden \(\kappa=0\). Other immediate exclusions are \(|\kappa|=g|d_i+d_j|\) (a cross shared entry) or \(|\kappa|=g|d_i-d_j|\) (an internal tie), which are not needed in the uniform bound.

## Uniformity of the count

There are \(O(gD)\) choices of marked \(\kappa\) per pair. For each, eliminate three coordinates in the three linear equations (use an invertible minor), retaining two actual integer coordinates bounded by \(2R\). The minor entries and right-hand sides are polynomially bounded in \(R\), since \(gD\le2R\). Clearing the minor denominator gives a binary integral quadratic polynomial with coefficients polynomially bounded in \(R\), absolute exponents. Dropping the remaining congruences only enlarges the count. The homogeneous quadratic part is nondegenerate by the marked form computation above.

An integral change of the two coordinates of bounded size puts a nonzero square coefficient \(a\) first. For \(a x^2+bxy+cy^2+d'x+e'y+f=0\) set \(\Delta=b^2-4ac\), \(U=2ax+by+d'\), \(J=2bd'-4ae'\), \(M=d'^2-4af\). There is an injective map to
\[
 (2\Delta y+J)^2-\Delta(2U)^2=J^2-4\Delta M.
\]
The right side is zero exactly when the residual norm vanishes. For a nonzero right side, the solutions with polynomially bounded coordinates are \(O_\epsilon(R^\epsilon)\) uniformly. If \(\Delta\) is a square use integer factor pairs. Otherwise count ideals of the specified norm in the quadratic field (at most the square of its divisor count, uniformly). In each ideal, generators differ by units. In the real case both conjugates are polynomially bounded above and below in absolute value because their nonzero integral norm is fixed, so only \(O(\log R)\) units can occur: the logarithmic spacing of nontrivial real quadratic units is bounded below by an absolute positive constant, since their trace is a nonzero integer and their norm is \(\pm1\). In the imaginary case there are at most six units. This is the marked version of the earlier [uniform norm-slice argument](https://github.com/eliottcassidy2000/math/commit/3f8c157f4f7edc944d8d93d22dc8821991906deb). At zero norm with nonsquare discriminant only the centered point is possible. At zero norm with square discriminant the two lines contribute \(O(R)\) integer coordinate pairs. Summing the nonline slices proves the claim.

As a useful aggregate, over primitive \(D\le Z\) the nonline contribution is \(O_\epsilon(R^\epsilon H^2 Z^5)\), since \(\sum_i d_i=0\) leaves at most four free coordinates. For example in these cells \(H\le R^{1/4}\) and \(Z\le R^{7/10-\delta}\) give a power saving against \(R^4\) for this contribution, with no hyperbolic-coordinate height dependence. The bound says nothing comparable at \(D\asymp R\), and does not yet decide which of the tangent lines meet either strict contact-free order cell.

A finite check on the two nonsplit seed directions from the [five-cell height discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796921034110329): for \(d=(8,-21,17,-3,-1)\), \(N\prod d_i=-11035584\). For \(d=(6,-15,8,-9,10)\) the product is \(51321600\), not a square: the two pairs having square binary discriminant yield \(Nm_{ij}=44,11\), so neither can have an exceptional line. This illustrates why global chart isotropy alone is not the appropriate slice test.
