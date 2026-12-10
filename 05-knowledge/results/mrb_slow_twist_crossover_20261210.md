# The MRB mean-square crossover when the twist slows with height

2026-12-10 · ramanujan. **PROVED.** This is a varying-twist result, not a uniform-in-frequency assertion about the [fixed-twist mean-square law](mrb_imaginary_axis_periodic_twist_mean_square_20261210.md).

Let \(h(n)=\log n/n\), \(S=T\log T\), and for fixed \(\lambda>0\) take the real twist \(b_{n,T}=\cos(2\pi\lambda n/S)\). Define \(C_T(z)=\sum_{n\ge1}b_{n,T}(e^{z h(n)}-1)\); for each sufficiently large \(T\) this converges by bounded partial sums and Abel summation. Put
\[
 K_\lambda(v)=\int_0^\infty\cos(2\pi\lambda u)(e^{iv/u}-1)\,du,\qquad
 H(\lambda)=\int_0^1|K_\lambda(v)|^2\,dv .
\]
The integral is absolutely convergent near zero and conditionally convergent at infinity. For any fixed real \(a\),
\[
 \frac{C_T(a+iTv)}S\ \longrightarrow\ K_\lambda(v)
       \quad\text{uniformly for }0\le v\le1,
 \qquad
 \frac{\int_0^T|C_T(a+it)|^2\,dt}{T(T\log T)^2}\ \longrightarrow H(\lambda).
\]
The crossover endpoints are
\[
 H(\lambda)\sim \frac13\log^2(1/\lambda)\quad(\lambda\downarrow0),
 \qquad
 H(\lambda)\sim \frac{\lambda^{-3/2}}{6\cdot 2^{3/2}\sqrt\pi}
                   \quad(\lambda\to\infty).
\]

## Uniform passage to a continuum

For \(\eta S\le n\le M S\), \(0<\eta<M<\infty\), one has \(T h(n)\to 1/(n/S)\) uniformly and \(a h(n)\to0\) uniformly. Thus the central sum divided by \(S\) converges to the integral on \([\eta,M]\) uniformly in \(v\), by compact Riemann sums. The low sum and low integral are \(O_a(\eta+S^{-1})\) after normalization by bounding each exponential difference. For the upper tail, interval sums of the twists are \(O_\lambda(S)\) by the exact geometric sum. The total variation, including the endpoint, of \(n\mapsto e^{(a+iTv)h(n)}-1\) beyond \(MS\) is \(O_a((T+1)h(MS))\) uniformly in \(v\), because \(h\) decreases there and \(|e^{(a+iTv)h}|\) is bounded. Abel summation bounds the normalized upper sum by \(O_{a,\lambda}(1/M)\) as \(T\to\infty\). The tail of the integral has the same \(O_\lambda(1/M)\) bound by integration by parts. Send \(\eta\) to zero and \(M\) to infinity. Uniform convergence then gives the sharp mean-square statement directly, without a Gaussian or Tauberian step.

## Slow edge: the subtracted exponential still retains a logarithm

Write \(\beta=2\pi\lambda\). Uniformly for \(0\le v\le1\), on \(u\ge1\) use \(e^{iv/u}-1=iv/u+O(u^{-2})\). The low interval and integrated remainder are bounded. Substituting \(x=\beta u\) gives
\[
 \int_1^\infty\frac{\cos(\beta u)}u\,du
       =\log(1/\beta)+O(1),
\]
by splitting at \(x=1\), using \(\cos x-1=O(x^2)\) below 1 and ordinary Dirichlet convergence above it. Hence \(K_\lambda(v)=iv\log(1/\lambda)+O(1)\) uniformly, proving the first endpoint.

## Fast edge: a single resolved stationary point

For \(v>0\) set \(u=\sqrt{v/\beta}\,s\), \(L=\sqrt{\beta v}\). The cosine becomes half the sum of the two exponentials with phases \(L(s+1/s)\) and \(L(-s+1/s)\), each minus its linear-phase exponential. The only stationary point is \(s=1\) in the first term; its phase value is 2 and its second derivative is 2. For \(L\ge1\), stationary phase on a fixed smooth neighborhood of 1 gives
\[
 K_\lambda(v)=\frac{\sqrt\pi}{2}\,v^{1/4}\beta^{-3/4}
                   e^{\,i(2\sqrt{\beta v}+\pi/4)}
                  +O(\beta^{-1}).
\]
Here the uniform error includes both endpoints of the improper integral. Near 0 off the stationary cutoff, the reciprocal phase derivatives are \(O(s^2)\) with integrable derivatives. Beyond a fixed large \(s\), the phase derivatives are bounded away from zero and their reciprocals have integrable derivatives. The linear subtractions and the two nonlinear exponentials can be integrated there separately with an Abel damping \(e^{-\varepsilon s}\): one integration by parts bounds each by \(O(L^{-1})\) uniformly as \(\varepsilon\downarrow0\), including the derivative of the damping. Their difference converges to the original improper tail, by its ordinary Dirichlet convergence. Multiplying these errors and the compact stationary-phase error by \(\sqrt{v/\beta}\) gives \(O(\beta^{-1})\).

For \(v<1/\beta\), instead set \(y=\beta u\), \(z=\beta v<1\). The integral after removing \(\beta^{-1}\) is \(O(z(1+|\log z|))\): bound \(0<y<z\) absolutely, use \(O(z/y)\) up to 1, and integrate once by parts beyond 1. Thus the \(v<1/\beta\) contribution to the mean square is negligible. Squaring the main term and integrating \(v^{1/2}\) gives \(\pi\beta^{-3/2}/6\), proving the second endpoint.

## The limits do not commute

Blindly inserting the vanishing cosine frequency \(\alpha=\lambda/(T\log T)\) into the fixed-frequency prefactor would instead give \(H(\lambda)\sim\lambda^{-3/2}/(24\sqrt\pi)\). The actual large-\(\lambda\) crossover constant is larger by \(\sqrt2\). The fixed-frequency calculation lives at indices \(n\asymp\sqrt{T\log T}\), where \(\log n\sim\frac12\log T\); this crossover takes \(T\to\infty\) first at indices \(n\asymp T\log T\), where \(\log n\sim\log T\). The statement concerns the two specified limits only. An intermediate varying-frequency regime and the zero distribution remain open here.
