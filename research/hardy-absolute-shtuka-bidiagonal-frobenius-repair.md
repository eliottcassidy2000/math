# Exact Frobenius repair for a fixed-coefficient bidiagonal flag

The [ordinary priority-flag repair](https://github.com/eliottcassidy2000/math/blob/86d24c918e8a1517df113113f99018bf3fe98e3f/research/erdos-absolute-shtuka-priority-flag-integral-repair-chain-rule.md) does not insist that an adapted line be Frobenius-stable. In the following restricted model, **every proper interval of the flag can have zero equivariant repair cost while the whole flag has any prescribed positive cost**.

Let \(R\) be a DVR with valuation \(v\), uniformizer \(\pi\) and fraction field \(K\). Let \(\sigma\) be a valuation-preserving finite-order automorphism of order \(f\), fixing \(\pi\). Let \(F=A\sigma\) act on \(R^n\), where \(A\) is upper bidiagonal and its diagonal units \(a_j\) and nonzero superdiagonal entries \(b_i\) are in the fixed ring of \(\sigma\). Assume the powers \(a_j^f\) are pairwise distinct. The given flag is the ascending coordinate flag. A repair means a finite-index sublattice with a basis of \(F\)-stable lines adapted to that flag.

The minimum valuation length is exactly
\[
\sum_{j=1}^n e_j,\qquad
e_j=\max_{1\le i\le j}\ \sum_{k=i}^{j-1}\bigl(v(a_j-a_k)-v(b_k)\bigr),
\]
where the empty sum is zero.

Indeed \(F^f=A^f\). Each \(F\)-stable line is an eigenline of \(A^f\), hence of \(A\), because the powers are distinct. Conversely the \(A\)-eigenline for \(a_j\) has its generator over the fixed field, with coordinate \(j\) equal to 1, later coordinates zero, and coordinate \(i<j\) equal to
\[
\frac{b_i\cdots b_{j-1}}{(a_j-a_i)\cdots(a_j-a_{j-1})}.
\]
This follows from the adjacent row equations, with no cancellation because there is only one path. The primitive integral generator is obtained by multiplying this vector by \(\pi^{e_j}\), and its line is \(F\)-stable. The sum of these primitive eigenline lattices is the largest split sublattice; every split lattice is contained in it. The basis matrix is triangular with diagonal \(\pi^{e_j}\), proving the formula.

For an arbitrary invisible interval defect take an unramified extension of \(\mathbf Q_p\) with its finite-order Frobenius, \(p>n\), all \(b_i=1\), and the diagonal \((1,2,\ldots,n-1,1+p^t)\) for \(t\ge1\). Every proper coordinate interval subquotient omits at least one of the congruent endpoints, so its diagonal differences are all units and its cost is zero. The whole flag has only \(e_n=t\), and all other \(e_j=0\). The ordinary coordinate flag is already split over \(R\); the obstruction is entirely equivariant. In dimension three, the normalized last eigenvector is \((1/[p^t(p^t-1)],1/(p^t-1),1)\), exhibiting the long entry directly.

This is an exact local semilinear model with fixed coefficients and separated eigenvalues for the linear iterate. It does not treat coincident \(a_j^f\), varying Frobenius coefficients, or reconstruction of the absolute shtuka.
