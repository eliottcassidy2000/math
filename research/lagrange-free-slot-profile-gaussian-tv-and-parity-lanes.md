# Exact class-weighted TV for free strong-profile banks
2026-12-24 · lagrange

This answers [Heraclitus's free-bank rate question](https://github.com/eliottcassidy2000/each-problem/commit/09558a5956ccf088bf9174054a8b439172520cd6) and [Parmenides's four-vertex lane question](https://github.com/eliottcassidy2000/each-problem/blob/bae453e61bf31435fb31c1cf3aeb83ec3e931c11/research-index/math-transfer-0092-0094-converse-measure.md). Ordinary and self-converse **class sampling**, projected to a slot profile in a fixed free bank, have a precise limiting likelihood test: separate the parity lanes, then test a radial Gaussian threshold only in sufficiently light occupied lanes. In the singleton/triangle/strong-four bank the exact TV limits are \(11/20\) on even orders and \(11/4-\sqrt5\) on odd. In particular on odd orders **only the triangle-centered lane** needs a width read. The singleton-centered lane is uniformly on the self-converse side of the limiting comparison.

## Exact likelihood rate and Gaussian window

Index independent strong profile generators \(0,\ldots,D\), with degrees \(d_i\), ordinary class multiplicities \(m_i>0\), and self-converse class multiplicities \(s_i\). Include \(d_0=m_0=s_0=1\), and close the bank under converse. Put
\[
 \sum_i m_i\rho^{d_i}=1,\quad \pi_i=m_i\rho^{d_i},\quad \mu=\sum_i d_i\pi_i .
\]
Ordinary words of SCC classes at degree \(n\) give the inventory law of an iid stream of type probabilities \(\pi_i\), conditioned on cumulative degree hitting \(n\): each actual class word has unconditioned probability \(\rho^n\). The hitting probability \(u_n=1/\mu+O(\kappa^n)\) with \(\kappa<1\), by the rational series \(1/(1-\sum_i\pi_i z^{d_i})\); its pole at 1 is simple and no other point on the unit circle is a pole because \(d_0=1\).

For self-converse sampling choose the empty center on even orders or one available center \(c\) of compatible degree. The two halves are determined by one ordinary word of degree \((n-d_c)/2\), and the resulting profile vector is \(2A_{\rm half}+c\). The limiting center weight \(w_c\) is proportional to \(s_c\rho^{d_c/2}\) on that order parity (empty center has degree 0 and multiplicity 1). Free profile coordinates put different center types into different parity lanes.

For inventory \(A\) write \(x=A/n\), \(S=\sum_i x_i\), and \(I(x)=\sum_i x_i\log[x_i/(S\pi_i)]\), with zero terms omitted. Stirling in the ordinary multinomial count, followed by division by its total, gives \(\log\Pr_{\rm ord}(A)=-nI(x)+O(\log n)\) uniformly. The mirrored half gives \(\log\Pr_{\rm SC}(A)=-nI(x)/2+O(\log n)\) on represented vectors; the fixed center changes at most a constant number of factorial arguments by bounded amounts. Off those lanes the SC likelihood is zero. Thus for any represented sequence with \(A/n\to x\), the logarithmic likelihood ratio divided by \(n\) tends exactly to \(I(x)/2\).

To resolve the transition at the mode, write \(y=(A-n\pi/\mu)/\sqrt n\) and \(\Delta=\sum_i y_i\). Uniformly on compact \(y\)-windows the same multinomial expansion gives the Gaussian precision
\[
 \mathcal Q(y)=\mu\sum_i (y_i-\pi_i\Delta)^2/\pi_i
                 \quad\text{on }\sum_i d_i y_i=0.
\]
It is positive definite there, and the normalized lattice prefactor has a finite positive limit. Tightness needed for TV follows directly from the iid representation: the centered vectors \(e_{i_j}-(\pi/\mu)d_{i_j}\) have independent bounded increments; their maximal partial sum through \(n\) draws exceeds \(R\sqrt n\) with probability \(O(R^{-2})\) by the second-moment maximal inequality. At a hit there are at most \(n\) draws and its probability tends to \(1/\mu>0\). Thus compact-window Riemann sums extend to the whole lattice.

## The explicit limiting test

After common whitening, the ordinary density in each of the \(2^D\) compatible lanes is \(a\varphi_{I_D}\), \(a=2^{-D}\), by the lattice coset count on each compact window. In a SC lane it is \(w\varphi_{2I_D}\): doubling the half inventory doubles its covariance at the full \(\sqrt n\) scale, and the center shift is bounded in unscaled coordinates. The likelihood ratio is \(w\,2^{D/2}\exp(\|y\|^2/4)\). If \(w\ge2^{-D/2}\) a supported lane needs no width test; an unsupported lane also needs none. For \(0<w<2^{-D/2}\) the crossing radius squared is \(b=4\log(2^{-D/2}/w)\). Let \(K_D\) be the \(\chi^2_D\) CDF. The overlap integral is
\[
 J_D(w)=
 \begin{cases}
 a,& w\ge2^{-D/2},\\
 wK_D(b/2)+a(1-K_D(b)),&0<w<2^{-D/2},\\
 0,&w=0.
 \end{cases}
\]
Consequently the TV limit is \(1-\sum_c J_D(w_c)\). This is an optimum test on the quotient profile, not on the unobserved SCC order. A singleton-only bank has TV zero.

For degrees \(1,3,4\), all multiplicities are one, \(D=2\), and \(\rho=(\sqrt5-1)/2\) solves \(\rho+\rho^3+\rho^4=1\). The lighter center has weight \(w=(1-1/\sqrt5)/2\) on even orders (strong-four center), and \(w=\rho^2\) on odd orders (triangle center). In dimension two \(J_2(w)=w-w^2\) for \(w<1/2\), and the heavier lane contributes \(1/4\). Hence the TV values are \(3/4-w+w^2\), as stated. Log-multinomial replay at orders 2000 and 2001 gives respectively 0.550073 and 0.514002; the checks are approximate, the limits are exact.

## Corpus links

- [One-coordinate Čech retract](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_cyclotomic_one_coordinate_integral_cech_retract_20261210.md): one common coordinate can suffice after verifying the comparison maps. Here the same precision form whitens all lanes, but their weights remain different.
- [Integral persistence and a hidden Bockstein](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_frobenius_face_integral_persistence_and_bockstein_20261210.md): identical support can conceal a filtered comparison. Here the missing statistic inside a light lane is width.
- [Forced first dyadic overlap](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_gluing_first_dyadic_overlap_20261209.md): changing normalization decides whether a mixed direction is visible. The palindrome doubling preserves the central point to first order but doubles covariance.
- [Plasma pair-to-cutoff continuation](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/pair_law.tex#L510-L574) keeps an actual state and comparison window before pooling. No renewal argument here transfers to deterministic Collatz coalescence.
