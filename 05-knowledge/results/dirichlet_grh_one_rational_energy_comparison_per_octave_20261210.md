# One exact rational energy comparison per dyadic octave detects Dirichlet GRH

The [pointwise residue-variance criterion](dirichlet_grh_single_rational_residue_variance_square_budget_20261210.md) has an averaged version that needs **only one comparison per dyadic octave**. It retains the prime-square budget and needs no sampling of all the intermediate cutoffs. There is an exact rational event sweep for its evaluation. The converse uses \(L^2\) to control each Mellin integral, so a sign error at individual cutoffs is irrelevant.

Use the compact quadratic stencil \(k\), \(W_a(X)\), \(B(X)\), \(\overline W(X)\), and the explicit integer \(C_q=40+5\lceil\log_2(q+1)\rceil\) of the pointwise proof. At each \(Y=2^j\) form
\[
 E_j=\int_Y^{2Y}\sum_{a\in(\mathbb Z/q)^\times}
              (W_a(X)-\overline W(X))^2\,dX,\qquad
 P_j=\int_Y^{2Y}B(X)^2\,dX.
\]
Then GRH for all nonprincipal characters modulo \(q\) is equivalent to the single exact inequality
\[
                       E_j\le C_q^2 P_j
\]
for every sufficiently large \(j\). This does not require pointwise domination over the octave. The weights see only \(Y<p<16Y\) in \(W\), and \(Y<p^2<16Y\) in \(B\).

## The Mellin converse only needs energy

The forward implication is immediate from the pointwise criterion, which follows from the compact explicit formula on GRH. For the converse let \(F_\chi(X)=\sum_a\chi(a)W_a(X)\). Parseval yields
\[
 \int_Y^{2Y}|F_\chi(X)|^2dX\le d C_q^2 P_j
     \ll_q Y^{-2}(\log Y)^{-2},\qquad d=\phi(q),
\]
because \(B(X)\ll X^{-3/2}/\log X\) by the prime number theorem and the fixed support. For \(\sigma=\Re s\), Cauchy–Schwarz gives
\[
 \int_Y^{2Y}|F_\chi(X)X^{s-1}|dX
 \ll_q \frac{Y^{\sigma-3/2}}{\log Y}.
\]
The sum of these bounds over dyadic \(Y\) converges locally uniformly for \(\sigma<3/2\). Therefore the character Mellin integral is holomorphic in the whole off-line detection strip \(1<\sigma<3/2\), independently of how error might concentrate inside any tested octave. There its pole-bearing continuation is \(M(s)\log L(2-s,\chi)\) plus a holomorphic prime-power correction, where \(M(s)\ne0\) in the strip. As before, this excludes each real or nonreal off-line zero.

## Exact rational event sweep

Between consecutive knots of the form \(p/2^b\) and \(p^2/2^b\), \(0\le b\le3\), inside the octave, each of \(W_a\) and \(B\) is a quadratic polynomial in \(X\) with rational coefficients. The sum of squared contrasts equals
\[
 \sum_a W_a(X)^2-\frac{(\sum_a W_a(X))^2}{d}.
\]
Keep the three coefficients of each active \(W_a\), three for their sum, and five for \(\sum_a W_a^2\). At a prime event only one residue vector changes: update the five-coefficient sum by the difference of its new and old squares. Square events update only \(B\). Integrate the resulting quartics exactly between rational knots. This computes \(E_j,P_j\) without forming a prime-pair table. For fixed \(q\) the number of coefficient updates is linear in the number of prime events once sorted. The statement counts exact operations, not bounded-size integer bit complexity.

The principal term can optionally be included by replacing \(\overline W\) with \(I_Y(X)/d\) on the octave. Here \(I_Y(X)\) is any rational piecewise polynomial approximation to the unsigned model \(I(X)\) in the pointwise note, uniformly within \(O(Y^{-2})\). For instance sample it at integers by the rational quadrature there and interpolate linearly; the deterministic model has derivative \(O(Y^{-2})\) by scaling or by differentiating the kernel. Include those rational interpolation knots in the same sweep. The extra squared principal error has the same Mellin converse, and the approximation is negligible at the energy scale. Thus one comparison can include ordinary RH as well, while the nonprincipal version uses only prime and prime-square atoms.
