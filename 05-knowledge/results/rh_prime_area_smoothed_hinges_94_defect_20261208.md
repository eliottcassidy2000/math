# One smoothing width, every dilation, and a squared quartic defect

Follow-up to the [one-sided prime-area test](rh_one_sided_prime_area_mobius_quartic_20261208.md), which handled raw dilation at least \(4/3\) under RH and reduced doubling to half-primes. Here \(4/3\) instead becomes a single **smoothing width**. After that smoothing, RH would give monotonicity for *all* positive dilation steps at once, and the sign of the derivative again needs checking only at rational prime hinges.

## 1. A positive window turns the dilation criterion into a derivative criterion

Let \(f(t)=e^{-2t}A(e^t)\), \(L=\log b>0\), and set
\[
J_b(t)=\int_0^L e^{h/2} f(t+h)\,dh,\qquad H_b(X)=X^2J_b'(\log X).
\]
The \(e^{h/2}\) tilt flattens the prime-square mode on the integration interval. For **every fixed \(b\ge4/3\)**, RH is equivalent to each of the following:
* \(H_b(X)\ge0\) for all large real \(X\);
* \(H_b(p/b)\ge0\) for all large primes \(p\);
* \(J_b(\log(aX))\ge J_b(\log X)\) for all large \(X\) and any one fixed \(a>1\).

Moreover under RH one gets a single tail on which \(J_b\) is strictly increasing, so the step may even depend on \(X\) and be arbitrarily small. This asserts nothing about all arbitrarily small steps before smoothing.

**Forward direction.** Under RH the previous area expansion reads
\[
f(t)=1/2-e^{-t/2}\Big(\tfrac23+\sum_\rho
              \frac{e^{i\gamma t}}{\rho(\rho+1)}\Big)+o(e^{-t/2}).
\]
The square term contributes \(L/3\) to \(e^{t/2}J_b'(t)\). The coefficient of a zero in the derivative has absolute value
\[
 \frac{|\rho-1|}{|\rho(\rho+1)|}
       \left|\frac{e^{i\gamma L}-1}{i\gamma}\right|
 \le \frac{2}{|\gamma|\,|\rho+1|},
\]
since \(|\rho-1|=|\rho|\). Differentiation of the error is justified by the exact identity \(J_b'(t)=e^{L/2}f(t+L)-f(t)-J_b(t)/2\), not by differentiating \(o(e^{-t/2})\). The zero sum is absolutely controlled by
\[
2\sqrt{1+\tfrac1{4\cdot14^2}}\,(2+\gamma_E-\log(4\pi)).
\]
Use \(|\gamma|>14\) (see the [verified zero table](https://www.lmfdb.org/zeros/zeta/)) and \(|\rho+1|\ge|\rho|\). For \(b=4/3\), the lower bound after subtracting this budget is \(0.00345228\ldots-o(1)\) times \(X^{3/2}\); \(9/4\) gives a wider margin.

**Converse.** The Mellin multiplier of \(H_b\), in addition to the old prime ramp transform, is
\[
(s-1)\,\frac{e^{(s-1/2)L}-1}{s-1/2}.
\]
The extra box factor has no zeros to the right of \(1/2\). The factor \(s-1\) removes the principal pole. A fixed-dilation difference has the alternative factor \(a^{s-1}-1\), also nonzero at every right-of-line zero in the open strip. There is no real pole above the line. Eventual positivity therefore implies RH by exactly the previous Landau argument. The derivative converse still works if one only bounds \(H_b(X)\ge-KX^{3/2}\).

**Hinges.** Put \(c=b^{-1/2}\). The contribution of prime \(p\) to \(H_b(X)\), divided by \(\log p\), is
\[
h_p(X)=
\begin{cases}
0,&X\le p/b,\\
2cX-\tfrac43c^3p-\tfrac23X^{3/2}/\sqrt p,&p/b\le X\le p,\\
-2(1-c)X+\tfrac43(1-c^3)p,&X\ge p .
\end{cases}
\]
This follows by integrating the individual ramp derivative from \(h=\max(0,\log(p/X))\) to \(L\). The middle piece is concave; the derivative jumps upward by \(c\) at \(p/b\), and downward by \(1\) at \(p\). Hence \(H_b\) lies above the chord between every two consecutive upward hinges, proving the prime-only test. The lattice is \(p/2\) for width 2 (odd primes are strict halves), \(3p/4\) for width \(4/3\), and \(4p/9\) for width \(9/4\). This is the same *kind of decomposition* as the original odds/evens-to-half-lattice move, not a rotational symmetry of primes.

At width \(9/4\), \(c=2/3\), and the prime kernel changes from negative to positive at \(p/X=27/38\). Indeed the old-prime threshold is \(3/[2(1+c+c^2)]\). On \(1<p/X<b\), the kernel divided by \(X\) is \(c(2-4v^2/3-2/(3v))>0\), \(v=\sqrt{p/(bX)}\in(c,1)\), since it factors as \(2c(1-v)(2v^2+2v-1)/(3v)\). Thus this version has a single internal supply/demand cut. This is a concrete signed matching target, not a proof of matching at all heights.

## 2. Two finite matrix axes and their Pythagorean legs

The [9/4 matrix reader](../../01-canon/theorems/THM-4568-the-nine-fourths-growth-lemma-is-exactly-sharp.md) uses separate concavity plus a tripling law; the [signed Collatz work](signed_collatz_rows_56_19_escape_20261204/README.md) has two marked odd steps with exact multiplier \((3/2)^2\). The useful transfers are to keep the positive interpolation and the two shift axes explicit, not to import a matrix multiplication exponent as a prime estimate. Widths \(9/4\) and \(4/3\) multiply to \(3\), and their logarithms are incommensurable by unique factorization. For a finite positive filter define
\[
L_b f(t)=\tfrac12(f(t)+\sqrt b\,f(t+\log b)).
\]
The matrix-product analogue is literal for shifts: \(L_b^m L_c^m\) has the rectangular product of the two binomial weight arrays. After subtracting the constant area baseline, each critical-line mode relative to the square bias is multiplied by \((1+e^{i\gamma\log b})/2\) on the first axis and likewise on the second. This is the sum leg on the unit circle; the difference leg is \((1-e^{i\gamma\log b})/2\). Their squared lengths sum to 1, exactly the half-angle version of the repo's [half-lattice Pythagorean slopes](chanpak_49_443_half_lattice_angular_rails_20261203/README.md). If a shift is an involution the two formulas are literally its even and odd projections. Here they are general unitary sum/difference responses, not projections.

For \(b=9/4,c=4/3\), no nonzero frequency can survive at modulus one on both axes. By dominated convergence on the summable zero coefficients, for *any prescribed fixed dilation \(a>1\)*, some finite \(m\) makes the smoothed difference strictly positive under RH; both positive filters preserve the prime-square bias, while their product attenuates every nonzero critical-line frequency. The converse follows from the nonvanishing of \(1+b^{s-1/2}\) and \(1+c^{s-1/2}\) for \(\Re s>1/2\). This is an alternative finite evaluation at rational scales. Unlike the continuous box proof it does not give one depth for arbitrarily short steps. The [Farey summand/multiplicand work](../../07-reflections/lrc14-farey-bipartite-summand-multiplicand-codex.md) uses \(3/4\) as the first reduced \(K_{3,4}\) packet; here \(3p/4\) is the reduced hinge of the same rational label. Neither reading implies the other's obstruction.

## 3. A norm-square of quartic defects, with a tiny certified tail

Use the previous folded entire \(F(u)=\xi(1/2+\sqrt u)\), and for each \(u_j=w_j^2\), counted with its multiplicity, put \(r_j=-1/u_j\). One normalized individual squared defect is
\[
(\Im r_j)^2=\frac{4(\beta_j-1/2)^2\gamma_j^2}{((\beta_j-1/2)^2+\gamma_j^2)^4}.
\]
For a generic quartet it equals minus the quadratic discriminant of the fold divided by \(4|w_j|^8\). RH is precisely \(\Delta:=\sum_j(\Im r_j)^2=0\); no cancellation between quartets is permitted. In matrix language, with \(T=\operatorname{diag}(r_j)\), \(\Delta=\|T-T^*\|_{\rm HS}^2/4\). The real and imaginary legs satisfy \(\sum|r_j|^2=\sum(\Re r_j)^2+\Delta\).

The missing norm can be read without labeling individual zeros. By Jensen's formula, for \(M(R)=(2\pi)^{-1}\int_0^{2\pi}\log |F(Re^{i\theta})/F(0)|\,d\theta\), we have
\[
\Delta=2\int_0^\infty M(R)\frac{dR}{R^3}
       -\tfrac12[z]\,\frac{F'(-z)}{F(-z)} .
\]
Indeed one zero of radius \(d\) contributes \(\log(R/d)_+\) to \(M\) and \(1/(4d^2)\) to this unscaled integral. The Taylor term is \(\sum r_j^2\), real by conjugation. The identity separates a radial squared mass from a signed second moment. Proving their equality, not estimating them by the same order of magnitude, is the target.

If all zeros through height \(H\) are on the line, the unconditional remaining defect is \(O(\log H/H^5)\): each possible off-line term above \(H\) is at most \(|\gamma|^{-6}\), and use the zero count \(O(T\log T)\) on dyadic ranges. [Finite verification](https://arxiv.org/abs/2004.09765) permits \(H=3\cdot10^{12}\). This tail bound is not a zero certificate: an arbitrarily high quartet can leave arbitrarily small positive defect. It pinpoints why a very accurate numerical match of the two sides cannot substitute for the identity.

The sign at *all* prime hinges and the vanishing of the quartic defect both remain unproved. The positive filters change which signed quantity the proof needs to control, without suppressing an off-line zero.
