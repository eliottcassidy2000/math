# A planted-score truncation goes past the three-block Potts barrier

For the [hidden balanced three-cycle with fair interiors](lagrange_tournament_three_block_potts_second_moment_barrier_20261211.md), the ordinary second moment grows exponentially above \(4\log 2\). This is not yet a detection transition. For every fixed \(0\le c\le 2.81\) the planted laws are **contiguous with respect to the fair laws**: events with probability tending to zero under fair also have probability tending to zero under planting. A truncated likelihood has the uniform-saddle second moment
\[
\frac{\exp(-c^2/9)}{1-c^2/9}
\]
throughout that range, even at and beyond the [four-saddle boundary](lagrange_tournament_three_block_potts_critical_window_20261211.md). This does not give an exact TV profile, prove mutual contiguity, or apply to deterministic Paley interiors. The noise-conditioning approach is related to the method of [Perry, Wein, Bandeira and Moitra](https://arxiv.org/abs/1807.00891); the score test and entropy estimates below use the signed determinant of this tournament model.

## 1. Truncate on a score typical under the planted partition

Orient each unordered edge once and write \(X_e\in\{-1,1\}\). For a balanced template \(A\) with entries \(A_e\in\{0,1,-1\}\), let \(b=\sqrt{c/n}\), \(M=\sum_e A_e^2=n^2/3\), and
\[
S_A=\sum_e A_eX_e,\quad W_A=\prod_e(1+b A_eX_e),\quad
\widetilde L=\mathbb E_A[W_A\,\mathbf1\{S_A\le bM+n^{5/4}\}].
\]
The template law has independent edges of means \(bA_e\). The score has mean \(bM\), variance at most \(M\), and passes the cutoff with probability \(1-O(n^{-1/2})\), uniformly. Thus \(L\ge\widetilde L\), \(\mathbb E_0(L-\widetilde L)=o(1)\), and \(\mathbb E_0\widetilde L\to1\).

Let \(P\) be the balanced overlap table of two templates \(A,B\), \(U=J/9\), and put
\[
\rho=\frac{\sum_e A_eB_e}{M}=9\det(P_\perp),\qquad q=9\|P-U\|_F^2.
\]
In particular \(|\rho|\le1\) and \(q\ge2|\rho|\). The fair expectation of \(W_AW_B\) is \(\prod_e(1+b^2A_eB_e)\le \exp(cn\rho/3)\). Under the probability law tilted by this product, edges remain independent and their means are \(b(A_e+B_e)/(1+b^2 A_eB_e)\). Hence the mean of \(S_A+S_B\) is \(2bM(1+\rho)+O_c(\sqrt n)\), uniformly in the table. Both cutoffs imply \(S_A+S_B\le2bM+2n^{5/4}\). Applying the bounded-variable Hoeffding inequality to the edge coefficients \(A_e+B_e\), whose squared sum is \(2M(1+\rho)\), shows that for \(\rho\ge0\) the log contribution before counting overlaps is at most
\[
\frac{cn\rho}{3}
-\frac{(2bM\rho-2n^{5/4}-O_c(\sqrt n))_+^2}{4M(1+\rho)}
=\frac{cn}{3}\frac{\rho}{1+\rho}+o(n)
\]
as an upper bound uniform in the table. Here uniformity follows by expanding the square on a bounded \(\rho\)-interval; the \(n^{5/4}\) threshold is \(o(n^{3/2})\). For \(\rho\le0\) the untruncated product already has log contribution at most zero.

## 2. Entropy certificate at \(c=2.81\)

The [sharp row entropy bound](lagrange_tournament_three_block_potts_second_moment_barrier_20261211.md) gives \(D(P\|U)\ge(2\log2)q/3\). A second bound near \(U\) is
\[
D(P\|U)\ \ge\ \frac q2-\frac{q^{3/2}}6.
\]
To see it put \(x=9P-J\) so \(q=\|x\|_F^2/9\). The scalar bound \((1+x)\log(1+x)-x\ge x^2/2-x^3/6\) follows from the nonnegative fourth derivative for \(x>-1\) and continues to \(x=-1\). Each zero-sum row \(y\) satisfies \(\sum_j y_j^3\le\|y\|_2^3/\sqrt6\): on the unit circle of the zero-sum plane the maximum has two equal entries by Lagrange multipliers. Each row norm is at most \(\sqrt{2/3}\|x\|_F\), since the sum of the three row vectors is zero. Thus \(\sum_{ij} x_{ij}^3\le\|x\|_F^3/3\), giving the claimed bound.

There is a strict negative entropy gap away from \(U\) in the truncated problem. To check positive \(\rho\), use \(4\log2>2.772\). If \(\rho\ge0.014\), the first entropy bound and \(q\ge2\rho\) apply since \(2.772(1.014)>2.81\). If \(q\ge2.028\rho\), the same numerical inequality suffices even without the \(1+\rho\) denominator. In the other cases \(q<2.028(0.014)<0.17^2\), and the second entropy bound gives \(D\ge (1-0.17/3)\rho > (2.81/3)\rho\). Thus \(D>(c/3)\rho/(1+\rho)\) whenever \(\rho>0\) in the stated range. For \(\rho\le0\), \(D>0\) unless \(P=U\). Compactness and the uniform Stirling estimate for the table mass now make all contributions outside any fixed neighborhood of \(U\) exponentially small, even with the \(o(n)\) in the score estimate.

## 3. The central contribution and the testing consequence

In a small fixed neighborhood of \(U\), the untruncated table contribution is bounded by a constant times a Gaussian envelope with scale \(n^{-1/2}\) in the four-dimensional table plane. Indeed \(D=(9/2)\|P-U\|_F^2+O(\|P-U\|_F^3)\), \(3c|\det(P_\perp)|\le(3c/2)\|P-U\|_F^2\), and \(c<3\). Thus the untruncated bound also dominates the truncated integrand there. On uniformly bounded \(\sqrt n(P-U)\) sets we have \(\rho=O(1/n)\). Each individual score under the double tilt has mean \(bM+O_c(\sqrt n)\) and variance \(O(n^2)\); both pass the \(n^{5/4}\) cutoff with probability \(1-o(1)\) uniformly there. This follows directly by summing the tilted means separately against \(A_e\) and \(B_e\). The lattice Gaussian integration at \(U\) is unchanged, yielding \(\mathbb E_0\widetilde L^2\to\exp(-c^2/9)/(1-c^2/9)\) by the central calculation in the companion note.

For any events \(E_n\) with null probability tending to zero,
\[
\mathbb P_{\rm plant}(E_n)\le \mathbb E_0(L-\widetilde L)
+\sqrt{\mathbb E_0\widetilde L^2\,\mathbb P_0(E_n)}\ \longrightarrow 0.
\]
All formulas are invariant under vertex relabeling, and contiguity therefore also holds for the ordinary isomorphism-class observations with orbit weights. This particular truncation reduces the signed positive-overlap exponent from \(c\rho/3\) to \(c\rho/[3(1+\rho)]\). The sharp entropy competition for that new exponent, and the effect of finer score constraints for sub-blocks, remain open here.
