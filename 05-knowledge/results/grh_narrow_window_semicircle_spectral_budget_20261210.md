# The sharp small-width PSD budget for differential GRH windows

**Proved for the absolute zero sum, not for the least one-sided sign bias.** Fix the finite weighted family in the [differential window sign test](grh_fixed_arbitrarily_narrow_differential_window_20261210.md). If its total weight is \(W\), the optimal absolute spectral budget among nonnegative log densities whose centered Fourier transform is also nonnegative is asymptotic to
\[
             \frac{32W}{\pi}\frac{\log(1/L)}{L^2}
\]
at log width \(L\downarrow0\), even when the density changes with \(L\). The optimum is supplied by the autocorrelation of a semicircle. The existing four exponential boxes give \(64\log 2\) in place of \(32\), with an explicit second term below. Dropping Fourier nonnegativity strictly improves on the PSD constant, so \(32\) is not an unrestricted lower bound.

## 1. From Dirichlet ordinates to a continuum budget

Use \(\widehat g(y)=\int g(t)e^{-iyt}\,dt\), and center a width-\(L\) probability density by writing it as a translate of \(L^{-1}g(t/L)\), with \(g\) supported on \([-1/2,1/2]\). Translation does not change the Fourier modulus. For the differential multiplier, divide by the base mass \(B(3/2)\); on the critical line the contribution from a zero of ordinate \(\gamma\) in absolute value is \(|\gamma||\widehat g(L\gamma)|\). Write \(E_L(g)\) for the sum of these quantities with the family's nonnegative multiplicity weights. The quantity formed from ordinates is defined without GRH; it bounds the indicated spectral terms in the explicit formula on GRH.

Put \(q=1\) for an included zeta term, and write \(a_i,q_i\) for weights and conductors. The combined count of both signs, including multiplicity, is
\[
 N(T)=\frac{W}{\pi}T\log T+\frac{T}{\pi}\sum_i a_i\log\frac{q_i}{2\pi e}
                      +O_{\mathcal F}(\log(2+T)).
\]
This follows from the [Dirichlet count](https://arxiv.org/abs/2005.02989) and the [zeta count](https://arxiv.org/abs/2107.06506); conjugation merely reflects the ordinate list. With \(L^{-1}\) the frequency scale, the measures
\[
 \frac{L}{\log(1/L)}\sum_{|\gamma|>0} b_\gamma\,\delta_{L|\gamma|}
\]
converge on compact intervals of the positive axis to \(W\,dy/\pi\). Consequently if \(|\widehat g(y)|=O((1+|y|)^{-2-\eta})\) for some \(\eta>0\), then
\[
 \frac{L^2 E_L(g)}{\log(1/L)}
       \ \longrightarrow\ \frac{W}{\pi}\mathcal E(g),
 \qquad \mathcal E(g)=\int_0^\infty y|\widehat g(y)|\,dy.
\]
For the tail, use \(N(T)\ll_{\mathcal F} T\log(2+T)\) on dyadic bands after \(y\ge R\ge1\); the rescaled error is \(O_{\mathcal F,g,\eta}(R^{-\eta}(1+\log R))\), uniformly for small \(L\). The compact-interval step follows directly from the count. Even without any decay hypothesis, compact truncation gives a lower bound for liminfs. In particular, for any sequence of varying probability profiles \(g_L\) one may pass to a weakly convergent subsequence on \([-1/2,1/2]\). Their Fourier transforms converge uniformly on compact intervals by the common support bound, so the normalized liminf is at least \(W/\pi\) times the integral for the limiting measure.

## 2. The PSD extremum is the semicircle autocorrelation

Consider a probability measure \(\mu\) on \([-1/2,1/2]\) with \(\widehat\mu\ge0\). If its spectral integral is finite, \(\widehat\mu\in L^1\) by the unit bound near zero and the \(y\)-weight at infinity, so it has a continuous density \(g\). By the one-dimensional [Boas–Kac–Krein half-support factorization](https://stat.uw.edu/research/tech-reports/convolution-roots-radial-positive-definite-functions-compact-support), \(g=h*\widetilde h\) for a possibly complex \(L^2\) function on \([-a,a]\), \(a=1/4\), where \(\widetilde h(t)=\overline{h(-t)}\). Thus \(\widehat g=|\widehat h|^2\) and \(|\int h|=1\).

Let \(|D|\) have Fourier symbol \(|y|\). With \(b(t)=\sqrt{(a^2-t^2)_+}\), the [fractional Laplacian power identity](https://arxiv.org/abs/1103.3387) gives \(|D|b=1\) on \((-a,a)\). Equivalently, take the Hilbert transform of \(b'\) and use the vanishing principal-value Cauchy transform of the arcsine density there. In the finite-energy class, \(\langle h,|D|b\rangle=\int \bar h\) (first use test functions supported in the open interval, then dilate slightly inward and mollify to approximate in \(H^{1/2}\)). Thus by energy Cauchy–Schwarz and Plancherel,
\[
 \mathcal E(g)=\pi\langle h,|D|h\rangle
 \ \ge\ \frac{\pi|\int h|^2}{\langle b,|D|b\rangle}
 =\frac{\pi}{\int b}=\frac{2}{a^2}=32.
\]
Equality forces \(h\) to be a constant phase times \(b/\int b\), which gives a nonnegative \(g_*=h*\widetilde h\) supported on the prescribed interval. This is the unique centered equality profile. Its transform is \([2J_1(ay)/(ay)]^2\), of order \(O(|y|^{-3})\), so section 1 supplies the matching upper bound. For the adaptive lower bound, take any sequence of PSD candidates approaching the normalized liminf, extract a weakly convergent subsequence, and use the compact truncation result. The limiting Fourier transform is nonnegative, so the factorization or an infinite spectral integral forces the same bound. This also shows that asymptotically minimizing normalized profiles converge weakly to \(g_*\).

## 3. What four boxes actually spend

In the algebraic test \(L=4\log A\). The scaled base density is a convolution of four densities proportional to \(e^{Ljx}\) on \([0,1/4]\), \(1\le j\le4\), followed by centering. Replacing each by its limiting uniform density changes its transform by \(O(L(1+|y|)^{-1})\), using its uniform density error and one integration by parts. Each factor independently is \(O((1+|y|)^{-1})\). Thus the absolute multiplier differs from \(\operatorname{sinc}^4(y/8)\) by \(O(L(1+|y|)^{-4})\). Summing after multiplication by \(|\gamma|\) costs \(O_{\mathcal F}(L^{-1}\log(1/L))\) in \(E_L\).

Writing \(I_j=\int_0^\infty y\operatorname{sinc}^4(y/8)(\log y)^j\,dy\) for \(j=0,1\), partial summation with the count in section 1 now gives
\[
 E_L=L^{-2}\left[
       \frac{W}{\pi}\big(I_0\log(1/L)+I_1\big)
           +\frac{I_0}{\pi}\sum_i a_i\log\frac{q_i}{2\pi}\right]
      +O_{\mathcal F}(L^{-1}\log(1/L)).
\]
Indeed the function \(y\operatorname{sinc}^4(y/8)\) and its derivative are integrable against the required logarithmic weights, and the logarithmic count error costs \(O_{\mathcal F}(L^{-1}\log(1/L))\). The constants are
\[
      I_0=64\log2,\qquad
      I_1=64\left[(3/2-\gamma_{\rm E})\log2+\tfrac32(\log2)^2\right].
\]
For example the Mellin integral \(\int_0^\infty u^{s-1}\sin^4u\,du\) equals
\(\Gamma(s)\cos(\pi s/2)(-4\,2^{-s}+4^{-s})/8\); use cosine differences for \(-2<\Re s<0\) and holomorphic continuation of the integral to \(-4<\Re s<0\). Expanding at \(-2\), canceling the pole, and substituting \(y=8u\) yields both values. The leading budget also holds uniformly for the original small shifts \(s=3/2+u-i\gamma\), \(0\le u\le1\): scaled exponential tilting changes each box by \(O(L(1+|y|)^{-1})\), and the scaled differential factor changes from \(|y|\) to \(|Lu-iy|\), an \(O(L)\) perturbation. This improves the old width order for the spectral part, not the separately estimated discretization errors at fixed small \(N\).

## 4. PSD really is a restriction

Choose a smooth even real \(\psi\) of integral zero supported strictly inside \((-1/2,1/2)\), away from zero. Take its positive mass nearer zero than its negative mass, so \(\int \psi(t)/t^2\,dt>0\). For small \(\epsilon>0\), \(g_*+\epsilon\psi\) is still nonnegative, since \(g_*>0\) on the chosen compact support, and is still a probability. The derivative of \(\mathcal E\) at \(g_*\) in this direction exists and equals
\[
 \int_0^\infty y\widehat\psi(y)\,dy
      =-\int \frac{\psi(t)}{t^2}\,dt<0.
\]
The first assertion uses positivity of \(\widehat g_*\) off its isolated zeros and domination by \(y|\widehat\psi(y)|\). The identity follows by inserting \(e^{-\delta y}\) and using the real part of \((\delta+it)^{-2}\), then letting \(\delta\downarrow0\). Thus this continuum and sampled absolute budget is strictly below \(32\) for some non-PSD profiles. The argument does not guarantee a zero-free Mellin detection strip for the perturbed profile, nor does it replace the algebraic test. The unrestricted sharp constant and the optimum under the original arithmetic and detection constraints remain open.

Archive inputs: [S202](../../00-navigation/S202.md) suggested separating a structural optimum from a fixed physical template; [S230](../../00-navigation/S230.md) suggested using a support boundary and its exact dual operator; [S250](../../00-navigation/S250.md) suggested recovering a leading scale by compressing the boundary Fourier data before optimizing.
