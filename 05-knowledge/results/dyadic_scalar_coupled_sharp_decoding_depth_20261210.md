# Sharp coupled decoding at one spare dyadic bit

December 10, 2026. The [coupled \((W,U)\) decoder](https://github.com/eliottcassidy2000/math/commit/e98bed2a8c91c188b744a87d6e31e66e1c44e713) originally requested separation of the weights mod a quarter of its Fourier-row modulus. That condition is unnecessary. With a priori weights in any integer interval of length \(Q=2^J\), one row at modulus **\(2Q\)** reconstructs every multiplicity, using a positive binary-trie Gram matrix. Here length means at most \(Q\) consecutive integers (diameter \(<Q\)). At modulus \(Q\), even *all integer-polynomial readings of the same variables* can fail for six positive weights. Thus one extra bit is sharp in the worst case under this natural prior.

## Upper bound: one row plus a trie inverse

Let \(M=2Q=2^K\), \(K=J+1\), and \(F(b)=\mathbb E e_M(W+bU)\). As in the linked decoder its zero set recovers the distinct weights mod \(M\), and the prior interval fixes their representatives. No two weights are antipodal mod \(M\), so for every recovered site \(u\), \(F(-u)\ne0\). If \(m_w\) are the unknown multiplicities, the vector of squared log magnitudes at these sites is exactly
\[
 \log_2 |F(-u)|^2=\sum_w C_{uw} m_w,\quad
 C_{uu}=0,\qquad C_{uw}=1-3K+3v_2(w-u)\quad(u\ne w).
\]
Define \(M_j(u,w)=\mathbf1_{u\equiv w\bmod2^j}\). The matrix
\[
 A=2I+3\sum_{j=1}^{K-1}M_j
\]
is positive definite with least eigenvalue at least 2, since each \(M_j\) is a block Gram matrix. Its diagonal is \(3K-1\), while its off-diagonal is \(3v_2(w-u)\). Thus \(C=A-(3K-1)\mathbf1\mathbf1^\top\). For at least two distinct weights, \(C\) has \(r-1\) positive directions (on the sum-zero space) and a negative one (all off-diagonal entries are strictly negative, so test the constant vector). Therefore it is invertible and the one row determines the multiplicities, with no assumption of separation mod \(M/4\). If only one distinct weight is present, evaluate its row at a conductor-four offset; each copy gives squared magnitude \(1/32\).

If the total number of weights is known externally, or read from \(U\) at conductor four, one can invert \(A\) instead by adding the common constant back. This gives the explicit uniform Euclidean stability bound \(1/2\) for the multiplicity inverse in log-magnitude units, after the support has been recovered. It does not say that very small raw Fourier values are easy to measure.

## Lower bound: all polynomial readings can alias

Take \(J\ge4\), \(R=Q/4\), and support \(u,u+R,u+2R,u+3R\) inside the prior interval. Compare multiplicity vectors \((2,1,1,2)\) and \((1,2,2,1)\). Both have total six, the same total on the even slots and the same weighted slot sum. These are a particular collision from the [fully occupied quartet law](https://app.slack.com/archives/C0CR5PHT4LR/p1796904408647489): the full joint law of \((W,U)\) agrees mod \(Q\). For completeness, at primitive \(W\)-frequency the quartet kills all entries in its own coset mod \(R\). Outside it the only varying phase occurs at effective conductor 8 and reads the weighted slot sum mod 4 (conductor 16 has an even phase unchanged by four-unit shifts, and all higher conductors have no unit change mod 8). At \(W\)-frequency of valuation one, the two possible weight labels are antipodal and their phase count reads only the parity-slot counts; at higher valuation the four weights equal one another in the finite register. So every joint Fourier coefficient agrees. At \(2Q\), the support and multiplicities separate by the upper argument.

More strongly, for every polynomial \(P\in\mathbb Z[x]\),
\[
 P(u+jR)\equiv P(u)+jR P'(u)\pmod Q
\]
because \(R^2\equiv0\bmod Q\). Hence the reading \(\sum_i P(w_i)S_i\bmod Q\), using the same independent scalar inputs \(S_i\), is an affine linear combination of \(W,U\) as a pair of random variables:
\[
 \sum_i P(w_i)S_i\equiv P'(u)W+(P(u)-uP'(u))U\pmod Q .
\]
It follows that **any joint collection** of such polynomial readings, even the entire family, aliases in the same example. This does not cover integer-valued polynomials with denominators, or readings of the \(S_i\) other than the indicated linear combinations. The failure is a first-jet collapse of the coefficient labels, not a shortage of observed polynomial moments.
