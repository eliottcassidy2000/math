# Fixed-size terminal degree two: rare stars dominate high moments

Continue the [fixed terminal norm-degree window](https://github.com/eliottcassidy2000/math/commit/e60589475e1a4ec53ddcf2ec1921f86e1f330905), but keep the number \(M\) of retained marks deterministic. Let \(n\) be even, let the marks be the \(Q=1\) set of a nondegenerate elliptic quadratic, and choose \(M\) retained marks uniformly without replacement. A successful degree-two reader is a two-plane \(U\) in the dual such that no retained row annihilates \(U\). Write \(X\) for the number of successful planes, and take the fixed-count critical scale
\[
 \lambda_n={n\brack2}_2(3/4)^M \asymp1.
\]
(There is a lattice effect in \(M\); statements using a fixed \(\lambda\) are along subsequences with \(\lambda_n\to\lambda>0\).)

* With high probability, no two successful planes share a line.
* Nevertheless, the expected number of **ordered triples with a common line and independent quotient directions** is \((9/2+o(1))\lambda_n^2\).
* The corresponding ordered quadruple expectation grows exponentially. In particular the fourth factorial moment of \(X\) diverges. This is not a contradiction with a putative weak Poisson limit: the large moments are contributed by an event with vanishing probability.

## Counting the common-line stars

Fix a nonzero functional \(a\), and distinct leaves \(U_i=\langle a,b_i\rangle\) with \(b_i\) independent modulo \(a\), for \(1\le i\le t\). A retained row is compatible with all leaves if \(a=1\), or if \(a=0\) and every \(b_i=1\). Under uniform independent binary readings this has probability
\[
 P_t=\tfrac12+2^{-t-1}.
\]
The elliptic mark restriction changes this by \(O_t(2^{-n/2})\) uniformly over all such systems of independent functionals. Indeed the nonconstant linear Fourier coefficients of the uniform \(Q=1\) mark law are \(O(2^{-n/2})\): for a nonzero linear functional, write it as the polar pairing with a fixed vector and complete the quadratic in the Gauss sum. Sum the fixed number of characters to test the allowed binary outputs. Sampling \(M=O(n)\) without replacement changes the ensuing \(P_t^M\) by a relative \(1+O_t(n^2/|Q^{-1}(1)|+n2^{-n/2})\), from the product of successive available good-to-total ratios. A mere absolute coupling error would not suffice for the rare events.

For \(t\ge2\), the common line is uniquely determined. The number of ordered stars is
\[
 (2^n-1)\prod_{i=0}^{t-1}(2^{n-1}-2^i)
 \sim 2^{(t+1)n-t}.
\]
For pairs, every common-line pair has the required independence. Since \((5/8)^2<(3/4)^3\), the expected common-line pair count vanishes exponentially. For \(t=3\), \(P_3=9/16=(3/4)^2\), while \({n\brack2}_2\sim 2^{2n}/6\), giving the stated constant. For \(t=4\), \(P_4=17/32\) and \(P_4^2>(3/4)^5\), which gives exponential divergence.

## The exact mechanism on actual retained rows

For any fixed \(a\), forget the rows where \(a=1\), which already pass every reader through \(a\). The remaining \(K\) rows lie in \(\ker(a)\). Conditions on \(b\) are linear in the quotient dual \(V^*/\langle a\rangle\): every one of those \(K\) evaluations must equal 1. If \(K>0\), the degree-two readers through \(a\) are either empty or an affine family of cardinality \(2^{n-1-R}\), where \(R\) is the rank of those \(K\) rows. The zero \(b\)-class is automatically excluded. If \(K=0\), all \(2^{n-1}-1\) nonzero \(b\)-classes are present. This exact conditional calculation needs no randomness and works on the elliptic set unchanged.

Thus a typical successful plane shares none of its lines with any other successful plane, but a rare line can support an entire affine family. Those events have to be removed or treated separately before using high moments to prove a fixed-count limit. No conclusion about the weak fixed-count degree-two law is asserted here.
