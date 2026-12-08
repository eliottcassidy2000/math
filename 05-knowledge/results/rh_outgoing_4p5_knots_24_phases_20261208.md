# The outgoing \(4p/5\) knots: twenty-four phases and a failure-density theorem

This develops the [smoothed prime-area hinge test](rh_prime_area_smoothed_hinges_94_defect_20261208.md) at the requested width \(5/4\), with the older marked torus, Ramanujan trace, square-lift and 9/4 work brought in at the end. It does not prove RH.

## 1. The \(5/4\) test really is equivalent to RH

Use \(b=5/4\), \(L=\log b\), \(f(t)=e^{-2t}A(e^t)\), \(J_b(t)=\int_0^L e^{h/2} f(t+h)\,dh\), and \(H_b(X)=X^2J_b'(\log X)\). The previous Landau converse and piecewise concavity used only \(b>1\); thus eventual positivity at \(X=p/b\) implies RH unchanged.

The forward direction needs a sharper estimate: \(L/3=0.07438118\ldots\) is below the old phase-free zero budget. On RH the square bias contributes \(L/3\) to \(H_b/X^{3/2}\); a conjugate pair of zeros with ordinate \(\gamma>0\) has total derivative amplitude at most
\[
\frac{4|\sin(\gamma L/2)|}{\gamma\sqrt{\gamma^2+9/4}}.
\]
For the first 24 positive ordinates use their actual phases, and for the remainder bound by \(2\sqrt{1+1/(4\cdot14^2)}\) times the unused mass in \(C=\sum_\rho|\rho|^{-2}=2+\gamma_E-\log(4\pi)\).

Here is a conservative finite certificate. Enclose the first 24 ordinates from the [verified table](https://www.lmfdb.org/zeros/zeta/) in radius \(0.001\) about
\[
14.135,21.022,25.011,30.425,32.935,37.586,40.919,43.327,
48.005,49.774,52.970,56.446,59.347,60.832,65.113,67.080,
69.546,72.067,75.705,77.145,79.337,82.910,84.735,87.425 .
\]
For each center \(g\), upper bound its amplitude by \(4(|\sin(0.22314355g/2)|+0.000113)/(g-0.001)^2\). This uses \(|\sin x-\sin y|\le|x-y|\) and \(0.22314355<L<0.22314356\). Lower bound its two-zero mass by \(2/(1/4+(g+0.001)^2)\). The sums are respectively \(<0.04739\) and \(>0.033064\). To check the decimal directions by rational arithmetic, expand sine at zero through degree 79; all arguments are below 10 and the Taylor remainder is less than \(10^{80}/80!<10^{-38}\). One replay used integer scaling \(10^{22}\), rounding each Taylor term toward zero and adding \(100\) integer units to the absolute sum; the aggregate upper bound before rounding to \(0.04739\) is \(0.047387343779122054\). With \(C<0.04619142\) and \(2\sqrt{1+1/(4\cdot14^2)}<2.0013\), the total derivative budget is \(<0.073662\). Thus, assuming RH,
\[
H_{5/4}(X)\ge (0.0007-o(1))X^{3/2}.
\]
This is uniform at all large real \(X\), hence at every large \(4p/5\). The 23rd ordinate is close to the third sinc notch (\(\gamma L/2\) close to \(3\pi\)), so using low phases really matters; the fact that 24 pairs suffice is not a group of order 24 or a claim of optimality.

## 2. An off-line zero cannot cause only sparse isolated bad knots

Let \(\Theta=\sup_\rho\Re\rho\). Suppose RH fails, so \(\Theta>1/2\). For every \(\sigma\in(1/2,\Theta)\), there are arbitrarily large \(X\) with \(H_b(X)<-X^{1+\sigma}\). Otherwise add \(X^{1+\sigma}\) and apply the Landau argument: the new term adds a pole only at \(s=\sigma\), whereas the box detects a zero to its right without creating a singularity on the real axis there.

For every fixed \(\epsilon>0\), the classical truncated [explicit formula](https://dlmf.nist.gov/25.16) yields \(\theta(y)-y=O_\epsilon(y^{\Theta+\epsilon})\). For \(\Theta<1\), truncate at a height comparable to \(y^2\) avoiding zeros, use \(\sum_{|\gamma|\le T}|\rho|^{-1}=O(\log^2 T)\), and remove prime powers at cost \(O(\sqrt y\,\log^2 y)\). At an integer jump the possible endpoint correction is \(O(\log y)\); equivalently start at half-integers and transfer using the monotonicity of \(\psi\). When \(\Theta=1\), Chebyshev suffices.

Differentiate the prime kernel \(h_p(X)\) from the preceding note away from its hinges. As a function of \(p/X\), its \(X\) derivative is piecewise smooth, compactly supported in \([0,b]\), bounded, and of bounded variation independently of \(X\). Its integral against the continuous prime model is zero, because \(A_{\rm cont}(X)=X^2/2\) gives \(H_b\equiv0\). Partial summation therefore gives \(|H_b'(X)|\ll_{b,\epsilon} X^{\Theta+\epsilon}\). This also bounds increments through the hinges: \(H_b\) is continuous and piecewise differentiable.

Take \(\sigma=\Theta-\epsilon>1/2\). Every sufficiently large point with \(H_b(X)<-X^{1+\Theta-\epsilon}\) is followed by an interval of length \(X^{1-3\epsilon}\) throughout which \(H_b<0\): the total variation bound is \(O(X^{1+\Theta-2\epsilon})\). For \(\epsilon\) small this interval, rescaled by \(b\), is longer than the [Guth–Maynard short-interval threshold](https://arxiv.org/abs/2405.20552). It therefore contains \(\gg X^{1-3\epsilon}/\log X\) consecutive prime hinges, all negative. This gives a new equivalent task: **it is enough to prove any fixed power saving in the number of negative outgoing knots**, up to height \(X\). In symbols for \(b=5/4\),
\[
\mathrm{RH}\quad\Longleftrightarrow\quad
\#\{p\le Y:H_b(p/b)<0\}=O(Y^{1-\delta})
\quad\text{for some fixed }\delta>0 .
\]
The forward direction is finiteness from §1. For the converse choose \(3\epsilon<\min(\delta,13/30)\). This does not assert a positive natural density of failures under non-RH; it rules out every power-saving exceptional-set bound. The same proof tolerates a fixed \(KX^{3/2}\) buffer in the sign test.

## 3. A sharper zero-defect tail and why it still is not zero

For the previous squared quartic defect, the contribution of a folded zero is at most \(4(\beta-1/2)^2/|\gamma|^6\). Use reflection and apply the [Selberg–Jutila density estimate as stated by Radziwiłł and Rodgers](https://arxiv.org/abs/1404.3080), \(N(1/2+u,T)\ll_c T\log T\,e^{-cu\log T}\) for a fixed \(c>0\). Layer-cake integration against \(2u\,du\) bounds the sum of \((\beta-1/2)^2\) in a height shell \(T<|\gamma|\le2T\) by \(O(T/\log T)\). Thus the remaining defect above a certified line height \(H\) is \(O(H^{-5}/\log H)\), two logarithms better than merely counting all zeros. This is still not vanishing. Its exact vanishing would exclude the negative blocks in §2, and conversely a power-saving estimate on those blocks would make the defect exactly zero via RH.

## 4. The archive mechanisms that survive transfer

* The [marked torus Euler return](strong_blue_games_20261020f/torus.md) keeps the actual winding pair, not just the closed count. Here the \(4,5\) ratio is retained in the marked hinge \(4p/5\), and \(\exp(i\gamma\log(5/4))\) is retained until after the sinc estimate. The archive's raw Euclid lift at \(4,5\) is \((9,40,41)\). Its other geometric reuse, [Gaussian squaring of \(3,4,5\)](leg7_micro_boundary_gaussian_divisors_20261204/README.md), gives \((7,24,25)\). These explain several recurring 4/5/24 sightings but do not give zero locations.
* There is a genuine torus-polynomial filter. In the [integral torus-knot rotation model](frozen_flow_torus_knots_prime_codes_20261130/README.md), the Alexander polynomial of \(T(4,5)\) is \(\Phi_{10}(z)\Phi_{20}(z)\). Its coefficients by themselves are not all nonnegative. An explicit nonnegative-coefficient multiple is
  \(1+z^4+z^8+z^{12}+z^{16}=\Phi_5(z)\Phi_{10}(z)\Phi_{20}(z)\).
  This completion is a positive five-scale observer: use \(z=b^{s-1/2}\) as the multiplier, i.e. the five shifts \(0,4L,8L,12L,16L\) with the square-mode tilt. Its roots are on the unit circle, so a critical phase may disappear but no right-of-line mode can. It preserves an eventual positive hinge-derived sign when applied afterwards. It does not by itself force positivity and does not identify zeta zeros with knot eigenvalues. The extra order-five sheet is retained rather than dividing by a signed polynomial. This is the same structural precaution as the [Euler/Hamilton marked transport audit](euler_torus_hamilton_transport_20261020/PUBLICATION_AUDIT.md): passing to an unmarked count can erase the inference.
* The [Ramanujan Pell trace-24 quartic](ramanujan_decimal_pell_trace_20261207/README.md) provides a countercheck: reciprocal quartic symmetry can describe a trace of 24 while having roots off its unit circle. The local folded discriminant, not reciprocal symmetry or a special trace, detects the RH defect. The earlier 9/4 matrix work's concavity survives as chord control between hinges, whereas a matrix exponent does not supply a bound for the bad-knot count.

What remains is the arithmetic step in §2. A proof can now target a power-saving exceptional count rather than every individual prime, without weakening the conclusion.
