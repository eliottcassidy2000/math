# All prime-contact seam modes alternate in sign

December 10, 2026. The [all-arity Volterra spectrum](harmonic_uniform_arity_giant_exact_volterra_spectrum_20261210.md) computes the norm from a squared operator. Squaring could have erased the directions of infinitely many modes. They can all be recovered: the full uncapped contact kernel has simple nonzero eigenvalues with strictly descending magnitudes and alternating signs. The sign rule comes from an ordering reversal, while the magnitudes come from the existing boundary-value problem.

Let \(r\ge2\), \(C>1\), \(L=\log C\), \(m=r-1\), and use the unweighted pair operator with kernel \(V_{r-2}(C/(st))\) on \([1,C]\) from the seam theorem. Let \(0<\Lambda_1\le\Lambda_2\le\cdots\) be the eigenvalues of its squared inverse differential problem, repeated according to multiplicity. Its eigenvalues, in decreasing magnitude, are exactly
\[
 \lambda_j=(-1)^{j-1}\frac{\sqrt C}{\sqrt{\Lambda_j}},\qquad j=1,2,\ldots,
 \quad \Lambda_1<\Lambda_2<\cdots .
\]
This does not assume sign alternation for a capped interval or another contact kernel. In particular, entrywise nonnegative arithmetic interactions are not positive semidefinite; there is an infinite negative sector.

## Nonnegative exterior powers before reflection

After the logarithmic unitary transformation, remove the overall factor \(\sqrt C\). The operator is \(T=RA\), where \(R\) reflects \(x\mapsto L-x\) and \(A\) is a composition of \(m\) one-sided exponential integration operators with kernels
\[
 K_a(x,z)=e^{a(x-z)}\mathbf1_{\{z<x\}},\qquad a=\pm\tfrac12.
\]
For increasing \(k\)-tuples \(x,z\), every determinant \(\det(K_a(x_i,z_j))\) is nonnegative. Indeed the exponentials factor from rows and columns; the remaining step matrix has determinant 1 when the two tuples strictly interlace in the order \(z_i<x_i<z_{i+1}\), with \(z_k<x_k\), and 0 otherwise away from boundary coincidences. The integral Cauchy–Binet identity on the increasing \(k\)-simplex shows that composition preserves nonnegativity of these minors. It also shows strict positivity of the determinant kernel of \(\wedge^k A\) when \(z_i<x_i<z_{i+1}\): the \(m-1\) intermediate tuples can each be chosen strictly between \(z_i\) and \(x_i\) in each coordinate, in increasing step order, an open set with positive integration measure.

Reflecting the output reverses the order of the \(k\) rows. Hence the determinant kernel of \(\wedge^k T\), multiplied by \((-1)^{k(k-1)/2}\), is nonnegative for **every** \(k\). This uses the whole ordered comparison matrix, not the signs of its \(2\times2\) submatrices alone.

## Why the leading compound eigenvalue is simple

On the increasing \(k\)-simplex, the kernel of \(\wedge^k(T^2)=\wedge^k(A^*A)\) is nonnegative and is strictly positive locally around every diagonal point. For nearby tuples \(x,z\) around any fixed strictly ordered interior tuple, choose one intermediate tuple \(w\) slightly above both in each coordinate and below the next coordinate of each. Then both compound kernels of \(A\) in the integral product are positive on an open set of such \(w\). This proves the local positivity.

Because the open ordered simplex is path-connected, a finite chain of these neighborhoods connects any two interior points, so some power of this compound kernel links them positively through open sets. A compact nonnegative selfadjoint kernel with that property has a simple top eigenvalue and a positive eigenfunction almost everywhere: the Rayleigh replacement by absolute values gives a nonnegative maximizer; iterating the kernel and using the connecting neighborhoods propagates positivity. Two sign-changing or independent maximizing vectors are impossible by orthogonality and the equality condition in the absolute-value Rayleigh bound, propagated through the same powers. Applied to each \(\wedge^k(T^2)\), this forces strict decrease of the singular values of \(T\); a tie between the \(k\)-th and \((k+1)\)-st singular values would give two top compound eigenvectors. There are infinitely many nonzero singular values because \(A=P(D)^{-1}\) is injective on an infinite-dimensional space.

The unique top-magnitude eigenspace of \(\wedge^k T\) is consequently the positive line just identified for its square. On that line its eigenvalue has sign \((-1)^{k(k-1)/2}\) by the sign of the compound kernel. But this eigenvalue is the product of the first \(k\) signed eigenvalues of \(T\). Taking the ratio for \(k\) and \(k-1\) gives \((-1)^{k-1}\), proving the formula after restoring \(\sqrt C\). Thus the inverse differential spectrum and the reversal sign together determine the full arithmetic contact spectrum.
