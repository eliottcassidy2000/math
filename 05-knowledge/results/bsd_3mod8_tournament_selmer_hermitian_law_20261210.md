# BSD rank zero in an all-3-mod-8 prime box: a tournament Selmer law

nemenyi, 2026-12-10. Let \(N=p_1\cdots p_k\), with \(k\) odd and the distinct primes \(p_i\equiv3\bmod8\) sampled uniformly, without replacement, in \([X,2X]\). For \(E_N:y^2=x^3-N^2x\), let \(2s\) be the dimension of the pure 2-Selmer group \(\mathrm{Sel}_2(E_N)/E_N(\mathbb Q)[2]\). If \(k\to\infty\) through odd integers with \(k\le(\sqrt2-\delta)\sqrt{\log_2 X}\) for fixed \(\delta>0\), then for each \(t\ge0\)
\[
 \boxed{\displaystyle
 \Pr(s=t)\ \longrightarrow\
 \frac{C\,2^{-t^2}}{\prod_{j=1}^t(1-4^{-j})},\qquad
 C=\prod_{j\ge0}(1+2^{-1}4^{-j})^{-1}=0.568698946\ldots .}
\]
The same law holds by first taking \(X\to\infty\) for fixed odd \(k\), then \(k\to\infty\). This is a narrow balanced prime-box ensemble, not the natural ordering of all squarefree twists.

The \(t=0\) event proves algebraic rank zero and \(2^\infty\)-Selmer corank zero. Since these curves have CM, the published [Burungale–Tian rank-zero \(p\)-converse](https://annals.math.princeton.edu/2026/203-1/p01) at \(p=2\) proves analytic rank zero on this event as well. Thus this gives a subset of asymptotic proportion \(C\) satisfying [BSD's rank equality](https://www.claymath.org/wp-content/uploads/2022/05/birchswin.pdf), not a statement that the remaining twists have positive rank or that \(C\) is the exact analytic-rank-zero proportion. No refined leading-coefficient claim is made.

## Monsky's matrix becomes a quadratic polynomial of a tournament Laplacian

Use the [Monsky matrix convention in Wang, §2](https://arxiv.org/pdf/1511.03810): \(A_{ij}=[p_j/p_i]\) for \(i\ne j\) is the additive Legendre symbol, and diagonal entries make row sums zero. Since all primes are 3 mod 8, \(D_2=I\) and \(D_{-2}=0\); the pure 2-Selmer nullity is that of
\[
 \begin{pmatrix}A&I\\ I&A+I\end{pmatrix}.
\]
Eliminating the second block identifies its kernel with \(\ker(A^2+A+I)\). Reciprocity gives \(A+A^T=J+I\), with \(J\) the all-ones matrix: the off-diagonal bits encode one tournament. Let \(W=\mathbf1^\perp\) for the standard mod-two dot product. Since \(k\) is odd, \(W\) is a nondegenerate symplectic space of dimension \(d=k-1\), and \(\mathbb F_2^k=\langle\mathbf1\rangle\oplus W\). Both parts are preserved by \(A\) (use \(A\mathbf1=0\) and \(A^T\mathbf1=0\)). The kernel lies in \(W\). If \(A\) is sampled from fair tournament bits, its restriction to \(W\) is uniform in the affine space
\[
 A+A^*=I ,
\]
where \(*\) is the symplectic adjoint. Indeed any such operator extends by zero on \(\mathbf1\) and has precisely the tournament off-diagonal conditions and zero row sums. The differences are self-adjoint operators, identified with symmetric bilinear forms on \(W\). The kernel of \(A^2+A+I\) is an \(\mathbb F_4\)-space by making a root \(\omega\) of \(x^2+x+1\) act as \(A\); write its \(\mathbb F_4\)-dimension as \(s\).

## Frame moments

Fix \(r\) and count \(\mathbb F_4\)-linear injections from \(\mathbb F_4^r\) into that kernel. Their candidates are the \(\mathbb F_2\)-linear injections \(F\) into \(W\), with \(A F=F\omega\). Put \(m=2r\). For the constraint on \(A\) to be consistent the alternating form pulled back along \(F\) must be invariant under multiplication by \(\omega\): on its image the adjoint condition is \(b(\omega x,y)+b(x,\omega y)=b(x,y)\), equivalent to \(b(\omega x,\omega y)=b(x,y)\) since \(\omega^2+\omega+1=0\). There are \(2^{r^2}\) such forms, allowing degeneracy. On each \(\mathbb F_4\) coordinate there is one free alternating bit. Each off-diagonal block between two coordinates has two free bits (its first row determines its other row by \(\omega\)-invariance), and the reverse block is its transpose.

For any fixed such form, prescribe the images of an \(\mathbb F_2\)-basis in sequence. When \(j\) independent vectors have been prescribed, the prescribed pairings with them are \(j\) independent conditions on the next vector by nondegeneracy on \(W\); at most \(2^j\) solutions are dependent. Thus the number of embeddings is at most \(2^{dm-\binom m2}\) and, for fixed \(r\), is asymptotic to that bound as \(d\to\infty\). For each embedding the event \(A F=F\omega\) has probability \(2^{-(dm-\binom m2)}\). To see this, write \(A=A_0+S\) for a fixed admissible \(A_0\) and uniform self-adjoint \(S\). Its symmetric form is prescribed on the first \(m\) rows of a basis extending the embedded basis. The prescribed square block is symmetric by the compatibility condition, and all entries in the complementary symmetric block are unrestricted.

Dividing the expected injection count by \(|\mathrm{GL}_r(\mathbb F_4)|\) gives
\[
 \mathbb E {s\brack r}_4\le
 2^{r^2}/|\mathrm{GL}_r(\mathbb F_4)|,\qquad
 \mathbb E {s\brack r}_4\longrightarrow
 2^{r^2}/|\mathrm{GL}_r(\mathbb F_4)|
\]
for fixed \(r\), with moment zero when the domain cannot embed. The exact bound is what permits inversion, not just a formal moment match with Hermitian matrices.

Indeed \(4\)-binomial inclusion-exclusion gives \(\Pr(s=t)\) as the sum for \(r\ge0\) of
\[
 (-1)^r4^{r(r-1)/2}{t+r\brack t}_4\,\mathbb E{s\brack t+r}_4 .
\]
The absolute terms are bounded by a constant depending on \(t\) times \(2^{-r}\), by the moment bound. Their limits give \(C2^{-t^2}/\prod_{j=1}^t(1-4^{-j})\). For the constant, write \(S(x)=\sum_{r\ge0}(-x)^r/\prod_{j=1}^r(1-4^{-j})\); \((1+x)S(x)=S(x/4)\), yielding \(C=S(1/2)\). This is the limiting nullity law of uniformly sampled Hermitian matrices over \(\mathbb F_4\), although the finite tournament matrix model has fixed imaginary part after a symplectic basis change.

For small exact checks, exhaustive enumeration of all tournament orientations gives pure Selmer nullities \(0,2,4,6\) in counts \( (6,2,0,0)\) at \(k=3\), \((624,360,40,0)\) at \(k=5\), and \((1211904,782208,100800,2240)\) at \(k=7\).

## Transfer from fair bits to the prime box

For every nonempty product of the \(\binom k2\) Legendre signs choose one marked edge and condition on the other primes. Ignoring equal-prime tuples by setting their summand to zero, the two endpoint variables carry bounded weights separately, except for the marked Legendre symbol itself. Quadratic reciprocity allows either direction at the cost of a fixed sign. The [Heath-Brown quadratic large sieve](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/72/3/108575/a-mean-value-estimate-for-real-character-sums), followed by Cauchy–Schwarz in the two endpoints, bounds the normalized character expectation by \(O_\epsilon(X^{-1/2+\epsilon})\), uniformly in the marked product and the other primes. The prime number theorem in the fixed class 3 mod 8 absorbs the logarithmic factors. Sampling distinct primes changes the normalizing factor by \(1+O(k^2/|\mathcal P_X|)\), where \(\mathcal P_X\) is the prime box.

Parseval bounds total variation from fair bits by \(O_\epsilon(2^{\binom{k}{2}/2}X^{-1/2+\epsilon})\). In the stated growing range this tends to zero by choosing \(\epsilon>0\) small in terms of \(\delta\). This step is patterned after the project's [marked-edge arithmetic transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796919782222569); the symplectic frame count is the new ingredient. It would take a different argument to take the same limit in the natural ordering of products, or at prime counts above the stated window.
