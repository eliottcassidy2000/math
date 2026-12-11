# Multiheight Dirichlet tails and the planar-walk cutoff

Extends [Ramanujan's separated two-height theorem](https://github.com/eliottcassidy2000/math/blob/a2694bb19049d95d149da3c4dd0b849da798d383/05-knowledge/results/grh_separated_critical_heights_strict_rare_tail_dependence_20261211.md), for the same prime polynomial, not for a zero test or GRH.

Fix \(k\ge2\). At \(X\sim Au^2(\log u)^4\), \(v=u^2(\log u)^3\), suppose the relative heights are \(h=(0,h_2,\ldots,h_k)\) with \(\max|h_j|\le\exp(\sqrt{\log X}/10)\) and every fixed nonzero integer combination of \(h_2,\ldots,h_k\) diverges in absolute value. E.g. \(h_j=B^{j-1}\), \(B=\exp((\log X)^{1/4})\), for \(j\ge2\). Let \(U_j\) be iid uniform unit phases, \(W_k=|\sum_jU_j|/k\), and put
\[
 \Psi_{A,k}(\theta)=\frac A2\int_0^1 \mathbf E\log I_0\left(\frac{\theta W_k}{2\sqrt{Ay}}\right)\,dy,\quad
 J_{A,k}=\sup_{\theta\ge0}(\theta-\Psi_{A,k}(\theta)).
\]
The all-\(k\) modulus tail has rate \(J_{A,k}\) at speed \(v\), either in the prime-phase model with shared phases or for actual primitive characters of prime conductor with \(\log q/(v\log X)\to\infty\) (all characters in the eligible family or either parity, uniformly over deterministic base height). The exact finite-rate cutoff is
\[
 A>A_k=\frac4{(\mathbf E W_k)^2}.
\]
Below cutoff the event is eventually impossible; at equality its rate is infinite. Above cutoff \(J_{A,k}>kI_A(1)\), the latter being \(k\) times the one-height rate. Quadrature gives \(A_3\approx14.5199,\ A_4\approx19.7729\); \(A_2=\pi^2\).

**Full relative torus.** After removing \(X^{ih_j}\) from each sample, an aligned overlay has local multiplier \(|\sum_j a_j e^{i\phi_j}y^{ih_j}|\), \(y=p/X\). On \([\eta,1]\) the very same effective prime partial summation as in the linked theorem works: the profile's variation is \(O(1+\max|h_j|)\) for bounded weights and tilts. Approximate the integral's continuous angular profile uniformly by finite Fourier polynomials. Every nonconstant relative mode integrates to zero in the log-\(y\) variable by its diverging frequency. The extra common angular rotation is immaterial for a norm, so averaging over the entire relative torus is exactly averaging over iid \(U_j\). This works uniformly in alignments, and also for fixed perturbed overlay weights. The small-\(y\) tail is \(O(\sqrt\eta)\) by \(\log I_0(x)\le x\). Applying the same argument to the local multiplier itself gives limiting attainable radius \(M_A=\sqrt A\,\mathbf E W_k/2\) of the aligned average.

**All moduli, not just the mean.** A finite angular net gives the upper bound for the simultaneous tail from the rate of the aligned average. For the lower bound write \(W=k^{-1}\sum_jZ_j\) for that average and \(D_j=Z_j-W\). Exchangeability on the full torus means that the first variation of the critical cumulant along \(W+\epsilon D_j\) vanishes: the partial derivatives at equal weights agree and the perturbation weights sum to zero. Differentiation is justified by the \(O(y^{-1/2})\) derivative bound on compact tilt ranges and smoothness of the Bessel radial function at zero. The [absolute-moment transfer and supporting-line proof](https://github.com/eliottcassidy2000/math/blob/f1dcabdaa7419ef49b8204df2f3274c5423c5bdf/05-knowledge/results/grh_two_height_critical_prime_phase_joint_tail_20261211.md) then applies to each difference. Character orthogonality transfers every fixed-speed even moment of every perturbed overlay, because only deterministic coefficients changed; the principal character remains negligible under the same conductor slack. The radial log moments differ by \(o(|\epsilon|)\) on compact saddles. Under the \(|W|^{bv}\) tilt at a radius slightly above one, the supporting-line inequality for the norm makes each \(\Re(\overline W D_j)/|W|^2\) tend to zero in probability. A finite union bound puts every modulus above one. Undo the tilt and move its radius down to one. At \(M_A=1\), on a positive-measure subset where the multiplier is bounded below, the logarithmic Bessel loss \(I_0(x)\ll e^x/\sqrt{x}\) forces the dual cost to diverge.

**Strict dependence.** Add a common outer angle to see \(\mathbf E I_0(s|\sum_jU_j|)=I_0(s)^k\). Strict Jensen for the logarithm then gives \(\Psi_{A,k}(\theta)<k\Psi_A(\theta/k)\) at positive tilt. In the dual, test \(k\) times the positive one-height saddle. This shows why pairwise decorrelation is insufficient for the rare tail.

**Many heights, after the fixed-bank limit.** The complex CLT gives \(\sqrt{k}W_k\Rightarrow R\) with Rayleigh density \(2r e^{-r^2}\). First moments converge since the second moments equal one. Hence \(A_k\sim16k/\pi\). For \(A=ak\) with fixed \(a>16/\pi\),
\[
 \lim_{k\to\infty}\frac{J_{ak,k}}k
 =\sup_{\tau\ge0}\left\{\tau-\frac a2\int_0^1\mathbf E
 \log I_0\left(\frac{\tau R}{2\sqrt{ay}}\right)dy\right\}>0.
\]
Substitute \(\theta=k\tau\) and use uniform integrability for locally uniform convergence. The limiting capacity is \(\sqrt{a\pi}/4>1\); at sufficiently large fixed \(T\) the limiting cumulant exceeds \(T\) by a positive multiple of \(T\), so convexity keeps the maximizing tilts bounded. The zero derivative at zero makes the limit strictly positive. By contrast, the independent prediction per height \(I_{ak}(1)\to0\): at every fixed positive tilt, the one-height cumulant grows at least logarithmically in \(A\) by integrating the small-argument quadratic Bessel bound, forcing the maximizing tilt to zero. This is sequential (first the height threshold at each fixed \(k\), then \(k\to\infty\)); no growing-\(k(u)\) conductor budget is claimed.
