# The real edge ladder is a rank-one weighted square matrix

The two unsigned real edge polynomials of degree \(n\) are characteristic polynomials of
\[
M=D-vv^{\mathsf T}.
\]
The diagonal \(D\) consists of the upper endpoints of the unsigned root slots. The squared coordinates of the one gluing vector are binomial:
\[
\begin{array}{c|cc}
 &D_{jj}&v_j^2\quad (1\le j\le n)\\ \hline
\text{odd rung}&j^2&\displaystyle \frac{2j^2}{4^n}\binom{2n}{n-j}\\
\text{even rung}&(j+\frac12)^2&
 \displaystyle \frac{j(j+1)}{4^n}\binom{2n+1}{n-j}.
\end{array}
\]
The signed spectra are their square roots with both signs (plus the even rail's permanent center). The full unsigned shift has exact trace \(n/2\) on both rails.

## Proof by the seam residues

For a monic edge polynomial \(F\), put \(P(T)=\prod_j(T-D_{jj})\). The residues of \(F/P\) at the diagonal poles have signs \(+\), because exactly the \(n-j\) larger roots lie above the \(j\)-th upper endpoint. Explicitly the nonmonic odd-rung value at \(j^2\) is \((-1)^{n+j}\), the normalized even-rung value at \((j+1/2)^2\) is \((-1)^{n+j}/(2j+1)\). These follow by terminating the cosine and sine central-factorial expansions respectively. Their monic multipliers are \((2n)!/4^n\) and \((2n+1)!/4^n\). Also
\[
|P'(j^2)|=\frac{(n-j)!(n+j)!}{2j^2},\qquad
|P'((j+\tfrac12)^2)|=\frac{(n-j)!(n+j+1)!}{j(j+1)(2j+1)}
\]
on the respective rails. The residues are exactly the displayed binomial weights. The determinant lemma gives \(P(T)(1+\sum_jv_j^2/(T-D_{jj}))=\det(TI-M)\).

If \(J\) is half the sum of \(L\) independent uniform signs, \(J\) is integer for \(L=2n\) and half-integer for \(L=2n+1\). The weights are the paired probabilities at \(J=\pm j\), multiplied by \(j^2\), and the paired probabilities at \(J=\pm(j+1/2)\), multiplied by \((j+1/2)^2-1/4\), respectively. All omitted central contributions have zero weight. Thus the trace loss is \(\mathbb E J^2=n/2\) or \(\mathbb E(J^2-1/4)=n/2\).

## A collective trace gate on rational factors

Let \(\lambda_j\) be the ordered unsigned eigenvalues. Ky Fan's principle, using the coordinate subspace for the largest \(n-k\) diagonal endpoints, gives
\[
0\le \sum_{j>k}(D_{jj}-\lambda_j)\le\sum_{j>k}v_j^2 .
\]
This is a simultaneous bound, not a sum of separate approximations to roots. The right hand side is a binomial second-moment tail. In either case it is bounded by
\[
2(k^2+L/2)e^{-2k^2/L},\qquad L=2n\ \text{or}\ 2n+1,
\]
using \(\Pr(|J|>t)\le2e^{-2t^2/L}\) and the tail integral for \(J^2\) (for the even rail using \(k\) as a slightly weaker common cutoff).

In the integer coordinate \(h=2u\), the monic unsigned polynomials are integral: multiplying the centered generating function coefficients by the factorial, the numerator satisfies the central-factorial product recurrence with integer coefficients in \(h\), and the denominator only adds integer multiples of the earlier products. After omitting the factor \(h\) on the even rail, write the resulting monic polynomial in \(h^2\). Every rational factor is monic integral as well. For any nonempty factor whose roots all have \(j>k\), the sum of the integer upper endpoints in \(h^2\) minus its trace is a positive integer. But it is at most \(4\sum_{j>k}v_j^2\). Whenever this tail is below 1, no such factor exists. In particular all factors must visit the first \(\sqrt{n(\log n+\log\log n+O(1))}\) addresses (choose the additive constant sufficiently large). This augments the separate large-address degree bound: an entire factor, however large, cannot hide in the high real addresses.
