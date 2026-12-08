# One geometric sequence of tournament boards detects the rightmost zeros

This sharpens the [primitive-conductor cube and signed-band test](primitive_cube_tournament_grh_20261208.md). Keep the same legal residue relabelings and signed responses. Change the height window, not the arithmetic.

## Gaussian window and sparsity theorem

Put \(t=\log X\), and write \(F_\chi(t)=D_\chi(e^t)\) for a primitive Dirichlet character's unrounded signed ramp difference. Fix \(\sigma>0\) and convolve in t with \(g_\sigma(v)=e^{-v^2/(2\sigma^2)}/(\sqrt{2\pi}\sigma)\); call the resulting function \(G_\chi(t)\). The residue version and the primitive cube use the identical convolution. If \(\beta_\chi=\sup_\rho\Re\rho\), then:

1. For **almost every one fixed phase** \(\theta\in[0,\log2)\), the sampled exponent \(\limsup_{j\to\infty}\log(1+|G_\chi(j\log2+\theta)|)/(j\log2+\theta)\) is \(\beta_\chi\), for **every** primitive character simultaneously.
2. Alternatively **fix the phase at 0** (or any predetermined constant). For almost every spacing \(h\) in any compact positive interval of nonzero length, the same holds at \(t_j=jh\). In particular one can keep the exact origin and vary the ratio in an arbitrarily small interval around 2.
3. For an entirely explicit version at exactly ratio 2, keep an equispaced grid of \(O(\log X/\log\log X)\) phases per octave. The maximum over the grid retains the exponent, without an exceptional-choice qualifier.

Consequently an \(O_q(X)\) bound on the squared length of the smoothed primitive cube, tested just along one of the generic progressions, is equivalent to Dirichlet GRH for that conductor. The same progression works across all conductors. Sufficiency uses exact exponents; the converse uses the original sharp GRH bound transported by convolution. It does not assert that the unshifted powers of two suffice.

## Proof: preserve poles, then transfer peaks to samples

We have \(|F(t)|\ll e^t\) by Chebyshev, and F vanishes for sufficiently negative t. The complex Gaussian integral defines an entire function, with
\[
 |G(x+iy)|\ll_\sigma e^{x+y^2/(2\sigma^2)}.
\]
The bilateral Laplace transform multiplies the old transform by \(e^{\sigma^2s^2/2}\); the negative-real-time tail of G decays Gaussian-fast, so removing it contributes an entire correction. The multiplier has no zeros and preserves every old pole. The integrated explicit formula gives \(F(t)=O_\chi(e^{\beta_\chi t})\) for \(t\ge0\); convolution gives the same upper bound, including sharp exponent \(1/2\) under GRH. The pole argument therefore shows the continuum limsup is exactly \(\beta_\chi\), even if it is not attained.

On a fixed-length band \([T,T+L]\), Taylor-expand about its center on radius \(\sqrt m\). Cauchy's estimate gives a degree-m approximation of uniform error
\[
 \exp(T-\tfrac12m\log m+O_{\sigma,L}(m)).
\]
With \(m=\lceil C T/\log T\rceil\) and a sufficiently large fixed C this is at most \(e^{-T}\) for large T. For \(0<\gamma<\beta_\chi\) there are infinitely many bands of the chosen width with sup norm \(\ge e^{(\gamma+\delta)T}\) for some \(\delta>0\). On those bands the bad set \(B_T=\{t:\ |G(t)|\le e^{\gamma T}\}\) has relative measure tending to zero. Rotate the approximating polynomial so that its value at a large point becomes a positive real number, take the real part, and apply [Remez's inequality](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5E124D9BA55A40737B6301E83B10B2D5/S1446788715000488a.pdf/norming_sets_and_related_remeztype_inequalities.pdf). The bound \(\sup_I |P|\le (4|I|/|B_T|)^m\sup_{B_T}|P|\) gives \(|B_T|/|I|\ll \exp(-\delta T/m)\). For the fixed ratio, the set of phases eventually bad on all peak octaves has measure zero by taking the infimum of their bad-set measures. No independence is used.

For fixed phase and variable spacing \(h\in[h_0,h_1]\), use bands of width \(L>h_1\), so every such lattice hits each band. If a lattice fails on a peak band, it hits its bad set at some index j comparable to T. Pulling that set back by \(h\mapsto jh+\theta\) has measure \(|B_T|/j\). The possible j range has \(O(T)\) indices and \(\sum 1/j=O_{h_0,h_1,\theta}(1)\); thus the total set of failed spacings on that peak band has measure \(O(|B_T|)\to0\). The same eventual-failure argument applies. Take countable intersections over characters and thresholds tending to their \(\beta_\chi\). For the deterministic grid, the degree-m equispaced interpolation norm on a fixed interval is at most \((2e)^m\): sum the bounds \(m^m/(i!(m-i)!)\) on the Lagrange terms. This is \(e^{o(T)}\), so samples recover the exponent despite that conditioning factor. These arguments require neither a largest-real-part zero nor a zero-spacing hypothesis.

## Keep the finite boards and, on GRH, read individual ordinates

At sample height \(X=e^T\), cut the log-height Gaussian off at \(|u-T|\le K\sqrt T\) for any \(K>\sqrt2\,\sigma\). Integrating the crude \(e^u\) bound against the discarded tail costs \(O(1)\), by completing the square. Each read uses only boards with labels up to \(2e^{T+K\sqrt T}=X^{1+o(1)}\). Convolving rounded boards costs \(O_q(1)\); taking the integer part of \(e^u\) also costs \(O_q(1)\) using the earlier Lipschitz estimate in ordinary height. Thus this is sparse in **reported readouts**, not in the number of possible prime labels processed per readout.

There is also a phase-independent spectral statement for the generic spacing of part 2. Choose h additionally outside the countable aliasing set where \(h(\gamma-\gamma')\in2\pi\mathbb Z\) for distinct ordinates of any primitive function. If its rightmost line has zeros (in particular under GRH), then
\[
 e^{-\beta_\chi t}G_\chi(t)=\sum_{\Re\rho=\beta_\chi}
 -m_\rho\frac{2^\rho-2}{\rho(\rho+1)}
       e^{\sigma^2\rho^2/2}e^{i\,\operatorname{Im}(\rho)t}+o(1),
\]
with distinct zeros in the sum. This follows from the integrated explicit formula and dominated convergence: the unaveraged coefficients are absolutely summable and below-line terms tend to zero after factoring out \(e^{\beta_\chi t}\). Along \(t=\theta+jh\), the Cesàro coefficient against \(e^{-i\gamma t}\) gives the displayed coefficient at \(\beta_\chi+i\gamma\), without mixing it with another ordinate. It is nonzero if that zero is present. If the boundary is attained, a nonzero coefficient also forces a positive lower density of samples of size at least a fixed multiple of \(e^{\beta_\chi t}\): the Cesàro mean of the absolute normalized stream is bounded below by the coefficient's magnitude, and the stream is uniformly bounded. This spectral assertion does not replace the Remez argument when the supremum is not attained.

The sampling cost has dropped from a dense linear-height mesh to one shared geometric sequence, or to an explicit polylogarithmic phase grid. The remaining arithmetic obligation is unchanged: bound the full-conductor signed prime-pair energy on the surviving sparse readouts.
