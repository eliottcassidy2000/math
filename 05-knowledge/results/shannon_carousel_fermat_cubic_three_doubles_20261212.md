# A cubic-form proof of the three-doubled-vertex carousel test

Independently proves [Hadamard's cubic certificate](https://github.com/eliottcassidy2000/math/commit/63e92640d7ece7fd2734d44988734e3ca05e3abd) by ordinary real linear algebra. No search over tournaments or large weight vectors is needed.

For a regular tournament with adjacency \(A\), store positive child weights \(w\) and form its weighted outgoing Laplacian \(L(w)=\operatorname{diag}(Aw)-A\operatorname{diag}(w)\). The reversal replaces \(A\) by \(A^\top\). For a regular tournament with at least three vertices, the following are equivalent:
1. The seam is a carousel.
2. The outgoing and incoming neighborhood rows are the same multiset.
3. \(\mathrm{tr}(L(w)^3)\) does not change under reversal for every positive weight vector.
4. The same trace does not change when exactly three weights are doubled from 1 to 2, for every choice of the triple.

## The Fermat cubic rigidity

In the cubic trace expansion only two types survive: \(\sum_i (Aw)_i^3\), and the negative of three times the cyclic-triangle weight sum. Terms with two off-diagonal arcs vanish (no directed digons), and the triangle contribution agrees under reversal. Thus the trace difference is
\[
 F(w)=\sum_i(Aw)_i^3-\sum_i(A^\top w)_i^3.
\]
The regular adjacency \(A\) is normal and invertible. Indeed \(A+A^\top=J-I\) commutes with \(A\) by regularity, and on \(\mathbf1^\perp\) the symmetric part is \(-I/2\), while on \(\mathbf1\) the eigenvalue is the positive regular degree. If \(F\) vanishes identically, the orthogonal matrix \(Q=A^\top A^{-1}\) preserves the Fermat cubic \(\sum_i x_i^3\). Its maximum on the Euclidean unit sphere is 1, attained precisely at the positive standard coordinate vectors (use \(\sum|x_i|^3\le1\), with equality only at a single supported coordinate). Consequently \(Q\) permutes these vectors. This gives \(A^\top=P A\) for a permutation matrix \(P\), which is exactly equality of the two neighborhood row multisets. Conversely that equality clearly gives equality of the cubic forms.

Transposing shows \(A=P A P^\top\), and \((I+P)A=J-I\). Hence \(I+P\) is invertible, so \(P\) has only odd cycles. If there were two distinct cycles, take one column from the second cycle and restrict to the rows of the first. On those rows \((I+P)v=\mathbf1\) forces \(v=\frac12\mathbf1\), incompatible with a zero-one adjacency. Thus \(P\) is one cycle. Index its cyclic shift by \(i\mapsto i+1\bmod n\); the equation \(A_{ij}+A_{i+1,j}=\mathbf1_{i\ne j}\) then gives precisely the arcs on nonzero even differences \(i-j\) modulo the odd \(n\). Scaling the cyclic label by the inverse of \(-2\) sends this to the standard carousel arcs. Conversely, on the standard carousel the incoming interval at a vertex is another outgoing interval; hence it passes the row-multiset condition.

## Why exactly three doubled entries suffice

Pure cubes in \(F\) vanish by equality of column sums. Terms \(w_i^2w_j\) vanish because their coefficients are multiples of the Gram difference \(A^\top A-AA^\top=0\). Thus \(F\) is squarefree homogeneous of degree three. Also \(F(w+\lambda\mathbf1)=F(w)\): expand the cubes and use regularity, equality of squared norms by normality, and equality of first moments. Therefore testing \(w=\mathbf1+\mathbf1_{\{i,j,k\}}\) reads exactly the coefficient of \(w_iw_jw_k\); this coefficient is six times the common predecessor minus successor count. Testing one or two doubled entries cannot see any coefficient, and for a regular seam both lower traces always agree. This yields a minimal positive-weight test within the family of first three trace moments.

The quadratic and cubic data used here play different roles: the quadratic Gram forces an orthogonal change of frame, and the cubic's extremizers force that change to be a permutation. This is about weighted quotient tournaments, not an assertion about absolute arithmetic positivity.
