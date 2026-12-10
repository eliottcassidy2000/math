# Splitting the semicircle beats the PSD budget without losing GRH detection

**Proved in the analytic differential-window class.** The [sharp PSD budget constant \(32\)](grh_narrow_window_semicircle_spectral_budget_20261210.md) can be beaten by a nonnegative compact log density whose Fourier transform still has only real zeros. Thus improving the budget does not require a Mellin zero in the detection strip. For a centered width-one profile, put \(a=1/4\) and convolve normalized semicircles of radii \(a-\delta\) and \(a+\delta\). Its absolute budget is
\[
            32-\frac{1024}{\pi^2}|\delta|+o(|\delta|),\qquad \delta\to0.
\]
For fixed small nonzero \(\delta\), scaling to width \(L\) gives this smaller leading constant times \((W/\pi)L^{-2}\log(1/L)\) in the actual weighted sum over the ordinates. This result does not assert that the convolution or window weights are algebraic. It does not determine the minimum one-sided sign bias.

## 1. Exact deficit identity

Let \(H_b(y)=2J_1(by)/(by)\), the normalized Fourier transform of the semicircle of radius \(b\), and extend it continuously at zero. For \(b_\pm=a\pm\delta>0\), set \(g_\delta=h_{b_-}*h_{b_+}\) where \(h_b\) is the semicircle density. The budget \(\mathcal E(g)=\int_0^\infty y|\widehat g(y)|\,dy\) satisfies
\[
 \mathcal E(g_\delta)=\frac1{b_-^2}+\frac1{b_+^2}
   -\frac12\int_0^\infty y\bigl(|H_{b_-}(y)|-|H_{b_+}(y)|\bigr)^2dy .
\]
Indeed \(\int_0^\infty y H_b(y)^2dy=2/b^2\) by the [half-Laplacian energy of the semicircle](grh_narrow_window_semicircle_spectral_budget_20261210.md#2-the-psd-extremum-is-the-semicircle-autocorrelation). The first two terms total \(2/a^2+O(\delta^2)\). The deficit is linear, not quadratic: the main contribution is from frequencies comparable to \(1/|\delta|\), where the two oscillations accumulate an order-one relative phase.

## 2. Compute the linear term by phase averaging

Take \(\delta>0\) and put \(s=\delta y,\ \vartheta=ay-3\pi/4\). Uniformly for \(b\) in a compact neighborhood of \(a\), the [large-argument Bessel expansion](https://dlmf.nist.gov/10.17) gives
\[
 H_b(y)=2\sqrt{2/\pi}\,(by)^{-3/2}\cos(by-3\pi/4)+O(y^{-5/2}).
\]
On \(s\) in any compact subinterval of \((0,\infty)\), replace \(b_\pm\) by \(a\) in the amplitudes at an \(o(\delta)\) integrated cost. With \(f(\vartheta)=|\cos\vartheta|\), the normalized deficit tends to
\[
 \frac4{\pi a^3}\int_0^\infty
        \frac{\mathbb E_\vartheta(f(\vartheta-s)-f(\vartheta+s))^2}{s^2}\,ds,
\]
where the expectation is uniform on a period. To justify the compact-interval averaging, subdivide into periods of \(\vartheta=as/\delta-3\pi/4\); the other argument and weight vary uniformly little per period. Both ends can then be discarded uniformly: for \(y\ge1\), differentiation in \(b\) and the Bessel derivative expansion give \(|\partial_b H_b(y)|\ll y^{-1/2}\), so the unnormalized contribution for \(y\le\epsilon/\delta\) is \(O(\epsilon\delta+\delta^2)\). For \(y\ge R/\delta\) it is \(O(\delta/R)\) by \(|H_b(y)|\ll y^{-3/2}\).

Expand \(f=\sum_{n\in\mathbb Z} c_n e^{2in\vartheta}\), with \(|c_n|=2/(\pi(4n^2-1))\) for \(n\ne0\), from elementary integration on a period. The mean square is \(2\sum_n |c_n|^2(1-\cos(4ns))\). The terms are nonnegative, so integrate termwise using \(\int_0^\infty (1-\cos(bs))s^{-2}ds=\pi|b|/2\). The result is
\[
 4\pi\sum_{n\in\mathbb Z}|n||c_n|^2
  =\frac{32}{\pi}\sum_{n\ge1}\frac{n}{(4n^2-1)^2}
  =\frac4\pi .
\]
The last series is \(1/8\) by subtracting successive inverse odd squares. Hence the deficit slope is \(16/(\pi^2 a^3)=1024/\pi^2\). Symmetry in \(\delta\) gives the stated absolute value. For each fixed split the product of transforms is \(O(y^{-3})\), so the [Dirichlet zero-count scaling](grh_narrow_window_semicircle_spectral_budget_20261210.md#1-from-dirichlet-ordinates-to-a-continuum-budget) transfers this strict improvement to the sampled spectral budget.

## 3. The zero-detection property survives

Every nonzero complex zero \(z\) of \(J_1\) is real: \(V(r)=J_1(zr)\) is a nonzero regular solution of
\[
          -(rV')'+r^{-1}V=z^2r V,\qquad V(1)=0.
\]
Integrating the energy against \(\bar V\) gives \(z^2>0\), with the origin boundary term zero since \(V=O(r)\); the quotient \(J_1(z)/z\) does not vanish at zero. Thus both factors of \(\widehat g_\delta\) have only real zeros. The product is not everywhere nonnegative when the budget is below \(32\), by the PSD extremum, but changing signs on the line is harmless for zero detection. In the Mellin coordinates of the [differential test](grh_fixed_arbitrarily_narrow_differential_window_20261210.md), the product's zeros lie on \(\Re s=3/2\); the same is true for the differential factor itself. At real \(s<3/2\) the multiplier is strictly negative because the underlying Laplace kernel is positive. Thus there is neither a hidden complex zero to the right of \(1/2\) in the Dirichlet variable, nor any loss of the real-zero sign reversal.

The analytic sign criterion also survives with eventual integer signs and a freely chosen deterministic bias above the absolute sum. One detail is that the differentiated kernel need not have a bounded derivative. Its real Fourier transform decays as \(O((1+|y|)^{-2})\), so its modulus of continuity is \(O(h\log(2/h))\) by splitting Fourier inversion at \(1/h\). In the compact prime-power sum, passing from adjacent integers to real \(X\) costs \(O(X^{-2}\log X)\), which still gives a correction holomorphic in \(\Re s<2\). To see the estimate, at most \(O(X)\) distinct powers contribute, each of weight \(O(X^{-2})\), and their kernel arguments change by \(O(X^{-1})\) when \(X\) changes by one. The change of the optional continuum center also satisfies this bound. The forward logarithmic-unweighting proof uses absolute summability and continuity of the shifted zero coefficients; the Bessel estimates persist uniformly for the bounded complex shifts. This gives the same eventual-sign versus infinitely-many-violations dichotomy, without the algebraicity or explicit all-\(N\) cutoff of the older box theorem.

The [shallow-wrap moment transition](gauss_shallow_wrap_moment_transition_20261210.md) suggested looking at the rescaled tail before differentiating the budget: the compact-frequency first variation vanishes, yet a frequency layer a reciprocal perturbation away controls the answer. The concrete new operation is to split the convolution root while keeping the real-zero Sturm–Liouville certificate for each factor.
