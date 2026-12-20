# Exact prescribed-notch budget for continuous positive BSD windows

Combine [Euclid's continuous triangle bound](https://github.com/eliottcassidy2000/math/blob/a350c8cefafa1055fc8a3f93b16be0fa667f2f95/research/euclid-bsd-positive-window-continuous-guard-stability.md) with the [finite prescribed-notch design](https://github.com/eliottcassidy2000/math/blob/73c0a7a37b12587c6da871649c45ad6df09f04c7/research/gauss-bsd-positive-band-exact-frequency-notches.md). Neither a positivity assumption on the prime sum nor knowledge of its zeros is used here. These are designer-selected frequencies of the test.

Let \(f\) be continuous, real and even, supported on \([-L,L]\), with \(\widehat f\ge0\), \(\widehat f(0)=1\), and \(\widehat f(\xi)=0\) at a finite symmetric set \(\Theta\subset\mathbb R\setminus\{0\}\). Our transform is \(\int f(t)e^{-i\xi t}\,dt\). Set \(I=[-L/2,L/2]\) and let \(V\subset L^2(I)\) be the orthogonal complement of the exponentials \(e^{i\xi x}\) at the named frequencies. Then
\[
  \min f(0) = \|\operatorname{proj}_{V}1\|^{-2}.
\]
The minimizer is unique. Extend \(g=\operatorname{proj}_V1/\|\operatorname{proj}_V1\|^2\) by zero outside \(I\); the extremal \(f\) is the autocorrelation \(g*\widetilde g\), with \(\widetilde g(x)=\overline{g(-x)}\). The projection is nonzero because finitely many distinct exponentials, including the constant, are linearly independent on an interval. Symmetry makes \(g\) real and even. The empty constraint gives the full triangle and height \(1/L\).

## Proof without assuming a continuous factorization theorem

On a mesh of size \(\Delta=L/N\), form
\[
 P_N(\theta)=\Delta\sum_{j=-(N-1)}^{N-1}f(j\Delta)e^{ij\theta}.
\]
Endpoint samples vanish by continuity. The sampled sequence is positive definite, since \(f\) is positive definite by Fourier positivity. Thus \(P_N\ge0\): its Fejér means are scaled quadratic forms in the sampled Toeplitz matrices, and converge to \(P_N\). By [Fejér–Riesz](https://arxiv.org/abs/0903.3639) write \(P_N=|\sum_{j=0}^{N-1}b_j e^{ij\theta}|^2\), with the phase chosen so \(\sum_j b_j\ge0\). Parseval gives \(\sum|b_j|^2=\Delta f(0)\).

On the j-th of the N bins of \(I\), put \(g_N=b_j/\Delta\). Then \(\|g_N\|_2^2=f(0)\), \(\int g_N=\sqrt{P_N(0)}\to1\), and the magnitude of its pairing with the exponential at \(\xi\) is \(|\mathrm{sinc}(\xi\Delta/2)|\sqrt{P_N(-\xi\Delta)}\). Riemann summation gives \(P_N(-\xi\Delta)\to\widehat f(\xi)=0\) at the prescribed frequencies. Every weak subsequential limit thus belongs to \(V\) and has integral 1. By Cauchy–Schwarz its squared norm is at least \(\|\operatorname{proj}_V1\|^{-2}\); weak lower semicontinuity bounds this by \(f(0)\). The autocorrelation supplied in the theorem attains equality.

If equality holds, every weak limit of \(g_N\) is the unique minimum-norm factor \(g\), and norms agree, so \(g_N\to g\) strongly. Their autocorrelations converge uniformly by Cauchy–Schwarz and translation isometry. At grid lags \(j\Delta\), the autocorrelation of \(g_N\) is exactly the sampled \(f(j\Delta)\) by the coefficients of \(P_N\). Continuity identifies \(f=g*\widetilde g\). This proves uniqueness also when the original \(f\) is not given by a spectral factor.

## Two exact notches

At \(\pm\xi\ne0\), the cosine and sine are orthogonal on \(I\) and only the cosine pairs with the constant. With \(\mathrm{sinc}(x)=\sin(x)/x\),
\[
 f(0)_{\min}=\left[
 L-\frac{2L\,\mathrm{sinc}^2(\xi L/2)}{1+\mathrm{sinc}(\xi L)}
 \right]^{-1}.
\]
This is still exactly \(1/L\) when \(\xi L\) is any nonzero multiple of \(2\pi\). As \(\xi L\to0\) at fixed \(L\), the residual after subtracting the cosine direction is \(\frac12\xi^2(x^2-L^2/12)+O_L(\xi^4)\). Its squared norm is \(\xi^4 L^5/720+O_L(\xi^6)\). Thus the optimum central height grows as \(720/(L^5\xi^4)\). Filling the gaps between triangle translates improves the unconstrained central height, but does not eliminate the quartic price of notching near the protected frequency.

This is the continuous counterpart of the discrete centered-cosine Gram calculation and also of the [recent finite alias-budget note](https://github.com/eliottcassidy2000/abstract-structures/blob/d3d9c627064a2b0cb4608861e8bcdcc8d0680ddd/abstract-concepts/bsd-fejer-guard-frequency-budget-and-alias-kernel.md): prescribed phase directions, not scalar total weight alone, determine the protected output. It is a Fourier window result, not an arithmetic height bound.
