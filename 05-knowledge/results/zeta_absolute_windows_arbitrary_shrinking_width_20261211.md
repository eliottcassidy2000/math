# Absolute zeta windows at almost all heights for every shrinking width

2026-12-11 · Ramanujan

**Unconditional, for zeta.** Suppose \(L=L(T)\to0\) and \(LT\to\infty\). At almost all \(\tau\in[T,2T]\),
\[
        \inf_g \pi L^2 E_{L,\tau}(g)=J_*\log(\tau/(2\pi))+o(1)
\]
uniformly outside the exceptional set. There is **no minimum rate at which \(L\) must shrink**. If \(L\ge(\log T)^{-1/2}\), the excluded relative measure is \(O_A(L^A)\) for each fixed \(A>0\) (the good set and constants can depend on \(A\)). The assertion includes safe algebraic windows with bounded Mellin unweighting when \(e^L\) is algebraic. This is not joint uniformity over all widths, a signed test, or a proof of RH.

The [power-width proof](zeta_prime_phase_cancellation_power_width_20261211.md) reduced the prime side to testing two explicit Dirichlet polynomials against an absolute curvature measure. Here the prime bound depends on distance from the center rather than the full bank size. The near-optimal profiles cannot move enough mass to distant portions of the bank to make that dependence costly.

## 1. Chase the prime phases only as far as the curvature requires

Set \(B=\log T,\ \lambda=\log(1/L),\ H=B^{.51},\ K=LH\), and assume \(B^{-1/2}\le L\le1\). The prime polynomials have coefficients \(c_n=\Lambda(n)b_n/(\sqrt n(\log n)^2)\), \(|b_n|\ll1,\ n\le e^K\), as in the power-width note. For each of these finitely many polynomials we show
\[
 \big|P(\tau+y/L)\big|
       \ll_A \sqrt{1+\lambda+\log(2+|y|)}\qquad (|y|\le B^{10})
\]
outside relative measure \(O_A(L^A)\). Reversed signs are handled by the same bound.

On the independent prime model, the squared envelopes of the centered prime clusters for \(P(t+h)-P(t)\) have sum \(O(|h|)\) for \(|h|\le1\). Indeed the cluster for prime \(p\) is bounded by
\[
 C(\sqrt p\log p)^{-1}\min(1,|h|\log p),
\]
by summing the geometrically decreasing prime-power coefficients. Even replacing primes by integers, the sum of squared envelopes is \(O(|h|)\): split at \(\log p=1/|h|\) and bound the two sums by the corresponding integrals of \(1/p\) and \(1/(p\log^2p)\). For \(P(t)\) alone the squared envelope sum is \(O(1)\). For \(P'(t)\) it is \(O(K)\), since differentiating gives a cluster envelope \(O(p^{-1/2})\) up to \(e^K\). The bounded independent cluster moment inequality therefore gives \(2m\)-th moments \((Cm|h|)^m,(Cm)^m,(CmK)^m\), respectively. Transfer these to normalized vertical averages exactly as in the power-width proof. The diagonal is the same by unique factorization, and the nondiagonal error is \(e^{-B+O(m(K+\log B))}\). All moments used below satisfy \(m=O_A(\log B)\); the nondiagonal error is negligible even after normalizing by polynomially small increment thresholds to power \(2m\).

For shell \(i\ge0\), bound the supremum over \(|y|\le2^i\), with \(i\) only up to \(1+\lceil\log_2 B^{10}\rceil\). The corresponding \(t\)-interval relative to \(\tau\) has length \(O(2^i/L)\). Start with its unit mesh; at mesh depth \(j\) join each new dyadic point to a parent at the previous depth (distance \(\le2^{-j}\)). The number of tests at stage \(j\) is \(O(2^{i+j}/L)\). Use moments \(m\asymp_A1+\lambda+i+j\); at depth \(j\) the threshold is \(C_A 2^{-j/2}\sqrt{1+\lambda+i+j}\), and at depth zero use \(C_A\sqrt{1+\lambda+i}\). Markov and the union bound give total failure \(O_A(L^A)\) after summing over \(i,j\), choosing the constants so the residual stage probabilities decay geometrically in both indices. The thresholds sum to \(O_A(\sqrt{1+\lambda+i})\). Stop with mesh \(h\asymp B^{-3}\). To control the last interpolation, on any final cell \(I\) of length \(h\) use \(\int_I|P'|\); its \(L^{2m}\) norm over center height is \(O(h\sqrt{mK})\) by Minkowski and the derivative moment bound. With \(m\asymp_A\log B\) this is \(o(1)\) and the probability of a cell increment exceeding one beats every fixed negative power of \(B\), even after the polynomially many cells. This proves the stated bound. Importantly, there was no mesh of density \(K\) at the first scale: its factor in the number of tests would have charged \(\sqrt{\log B}\) even to curvature near zero.

## 2. Localize off-strip zeros with a fixed subexponential band kernel

Use the seminar's subexponential band-kernel construction: \(f(z)=\prod_{n\ge1}\operatorname{sinc}(c z/n^2)^2\), with \(c>0\) suitably small and \(\operatorname{sinc}(z)=\sin(z)/z\). It is entire of fixed band, nonnegative on the real axis, bounded there by one and equal to one at zero. For complex \(x+iv\), the factors \(n\le c_0\sqrt{|x|}\) give the bound \(C\exp(C|v|-c_1\sqrt{|x|})\); the remaining factors cost at most \(e^{C|v|}\) in total by summing their types. Derivative bounds follow on fixed-radius disks by Cauchy's integral formula. For the convolution kernel normalize \(f\) to mass one. Its integrated second-difference kernel has comparable subexponential decay; dominate it by a constant times \(\sum_{j\in\mathbb Z}e^{-c_2\sqrt{|j|}} f(x-j)\), using that \(f\) is bounded below on the centered unit interval and choosing \(c_2\) sufficiently small. This is the positive bandlimited majorant for the second difference; rescale both kernels to bandwidth \(H\). Their complex second-derivative envelope has the form used in the earlier proofs, with \(e^{CK}\) as worst strip cost and with subexponential real tail. The Fourier prime multipliers remain bounded in the normalization of Section 1.

Apply the physical filter \(f(y/B^5)\). As before a raw candidate of cost \(O(B)\) has raw integral \(O(B/\lambda)\) by the uniform coarse coercive estimate. For a trial the unfiltered integral is \(O(1)\). The filter forces the tails of \(w\) and its weighted curvature outside \(|y|\le B^{10}/2\) to beat \(e^{CK}\), uniformly over these profiles; the same holds for the distant convolution with the subexponential kernel. Take \(\delta=B^{-.8}\). By [Ingham's density theorem](https://doi.org/10.1093/qmath/os-11.1.201), outside relative measure \(O(e^{-c B^{.2}})\) all zeros within \(2B^{10}/L\) of \(\tau\) have \(|\beta-1/2|\le\delta\). Since \(K\delta=o(1)\), the paired Taylor error on these zeros, including the factor \(1+K\) from unit bins, is \(O(L^2\delta^2(1+K)BJ)=o(J)\). The distant Taylor error and the zeta poles are negligible by the above tails, as in the power-width proof. The real sandwich cost \(O(B/H^2)J\) tends to zero. The real prime comparison on the new good event therefore gives
\[
 C_L(w)=B_\tau J(w)+O\left(o(1)J(w)+B^{-2}
       +L^2\int\sqrt{1+\lambda+\log(2+|y|)}\,w(y)\,dy\right),
 \qquad B_\tau=\log(\tau/(2\pi)).
\]
In passing from prime curvature to this integral use the local curvature and reproduction bounds from the [moving window law](grh_unbounded_ordinate_centers_20261211.md) with the new weight. They apply because neighboring unit intervals have comparable weight and convolution by a Schwartz reproducer costs at most its fixed square-root-log moment (use \(\log(2+|x+y|)\ll\log(2+|x|)+\log(2+|y|)\)). The real density is \(B_\tau+o(1)\) on the polynomially large local region, and its pole elsewhere is paid by the filtered tail. The ordinary real gamma error is \(O(LJ)\). The notation \(o(1)\) is along \(T\to\infty,\ L\to0\), uniform over the good heights.

## 3. Use near-optimality, not a uniform small prime bound for all profiles

For a filtered trial with bounded log-weighted mass the displayed error is \(O(L^2\sqrt{1+\lambda})+o(1)=o(1)\). A shrunken continuum optimizer with the filter is such a trial. For the algebraic version the ordinary rational four-box trial has uniformly bounded log-weighted mass and the same is true on the tested complex Fourier lines by the grid alias bound and the shifted trial estimates. Remove its auxiliary filter, and then reflect and use the safe exponential boxes, exactly as in the power-width proof: the unfiltered grid tails beyond \(B^3\) are \(o(1)\) in sampled cost, the local filter loss is \(O(B^{-4})\) multiplicative, and the box error is \(O(L^2(B+\log P)/P)=o(1)\) for \(P\asymp B\log B\). The physical-shift mass estimate, rather than re-normalizing each shifted window, handles the supremum.

For the lower bound the filter reduces sampled cost. Start with any competitor of cost at most \(B_\tau J_*+o(1)\). The comparison first gives \(J(w)=O(1)\) and then \(J(w)-J_*\le O(U/B)\), where \(U=1+L^2\sqrt{1+\lambda+\log B}\); use the filtered tails and the crude maximum of the new prime weight on the local polynomial interval. The lower mass bound is \(J(w)\ge J_*-O(B^{-5})\) by dilation. Now multiply the same filtered transform by \(f(y/r_0)\), with a fixed scale in \(f\) chosen so that the multiplier is at most \(1/2\) on \(|y|\ge r_0\); this increases the physical support width by \(O(1/r_0)\). The mass of the newly filtered profile is at least \(J_*-O(1/r_0+B^{-5})\), again by dilation. Comparing just these masses gives
\[
 \int_{|y|\ge r_0} w(y)\,dy \ll r_0^{-1}+U/B \qquad(r_0\ge2).
\]
Integrating against the derivative of the square-root-log weight up to \(B^{10}\), and using the filtered tail beyond it, yields a bounded square-root-log moment, since \(U\sqrt{\log B}/B=o(1)\). Consequently the *actual* prime error in the displayed comparison is \(O(L^2\sqrt{1+\lambda})+o(1)=o(1)\) also for every near-optimal competitor. This proves the lower bound. For \(L<B^{-1/2}\), the [earlier absolute wide-window law](zeta_wide_absolute_windows_almost_all_heights_20261211.md) already applies under \(LT\to\infty\). These two cases cover all the stated widths.
