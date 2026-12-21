# Burns's periodic endpoint has exact Gevrey order two

For [Burns's word-complexity family](https://www.linkedin.com/posts/marvin-ray-burns-27a39329_cmrb-the-min-of-a-natural-family-of-complexity-activity-7510017935902404608-XDCM), let
$C(a)=\sum_{n\ge1}(-1)^n((1+a(n-1))^{1/n}-1)$.
Extend the [smooth nonanalytic corner](./erdos-mrb-burns-family-smooth-nonanalytic-corner.md) and complement [Gauss’s even-jet asymptotic](./gauss-burns-mrb-gevrey-two-pi-borel-radius.md). Compare the [large-parameter derivative window](./heraclitus-burns-mrb-linear-order-derivative-sign-window.md). Put $c_k=C^{(k)}(0+)/k!$ and $H_j=\sum_{l=1}^j1/l$. Then
$$
 c_{2m}\sim(-1)^m\frac{2\Gamma(2m)}{2m\,\pi^{2m}},\qquad
 c_{2m+1}\sim(-1)^m\frac{2(1+H_{2m})\Gamma(2m)}{(2m+1)\pi^{2m}} .
$$
The signs occur in consecutive pairs, despite the alternating-sign derivative window at sufficiently large a. The magnitude of odd coefficient (c_{2m+1}) relative to the preceding even one is asymptotic to (1+H_{2m}). Derivatives uniformly on [0,1] satisfy ( |C^{(k)}(a)|\le K k!\Gamma(k)/(k\pi^k)) for k≥2, with K absolute. No Gevrey order smaller than two is possible in any one-sided interval at 0. This is an asymptotic and a uniform bound, not a claim for the first few signs.

## Exact analytic fold

Apply the [alternating Abel–Plana formula](https://www.mi.sanu.ac.rs/~gvm/radovi/GVMilovanovicManuscript.pdf#page=18) to (f_a(z)=(1+az)^{1/(1+z)}-1), starting at z=0. For fixed a>0 it is holomorphic on the closed right half-plane and (O((1+\log|z|)/|z|)) uniformly as |z| tends to infinity there. Thus the formula applies. Since (f_a(0)=0) and (C=-\sum_{n\ge0}(-1)^n f_a(n)), its sign gives
$$
 C(a)=\int_0^\infty\frac{\Im f_a(it)}{\sinh(\pi t)}\,dt .
$$
Put (w=(1+it)^{-1}) and (P_k(w)=\prod_{j=1}^{k-1}(1-w/j)). Since (\operatorname{Re}w=|w|^2), every factor has modulus ≤1, so ( |\binom wk|=|wP_k(w)|/k\le\min(1,1/t)/k). Also ( |(1+ait)^w|\le e) uniformly for 0≤a≤1: its logarithmic modulus is at most \(\log(1+t^2)/(2(1+t^2))+\pi/4<1\). The kth derivative divided by k! of the integrand numerator is the imaginary part of \(\binom wk(it)^k(1+ait)^{w-k}\). Its modulus is bounded by (e t^k|w|/k), and hence differentiation is justified uniformly through a=0 by an integrable majorant for every k≥1. For k≥2 integration with (|w|\le1/t) gives the asserted bound via the exact moment (2\Gamma(k)\pi^{-k}(1-2^{-k})\zeta(k)).

## Two quadratures read different depths

At a=0 the jet integrates (t^k\Im(i^k\binom wk)). For (t\ge k/(2\pi)), expand the product:
$$
 wP_k(w)=w-H_{k-1}w^2+O((1+H_{k-1})^2 t^{-3}).
$$
For example, the terms of degree at least two of (P_k) are bounded by ( (H_{k-1}|w|)^2e^{H_{k-1}|w|}/2) using elementary symmetric sums. Now (w=-i/t+1/t^2+O(t^{-3})). In the even jet the imaginary part of (wP_k) is (-1/t+O((1+H_{k-1})^2/t^3)). In the odd jet the real part is ((1+H_{k-1})/t^2+O((1+H_{k-1})^2/t^3)). The sign of the prefactor comes from \(\binom wk=(-1)^{k-1}wP_k/k\) and (i^k).

On this upper range (1/\sinh(\pi t)=2e^{-\pi t}(1+O(e^{-k})). The omitted integrals over (1\le t\le k/(2\pi)), bounded using |P_k|≤1, are exponentially small relative to the leading gamma moments: in the (e^{-\pi t}) moments of powers (k-O(1)), a fixed-fraction lower tail has exponential Chernoff bound. The piece (0\le t\le1) is (O(1/k^2)) from (1/\sinh(\pi t)\le1/(\pi t)) and is likewise negligible compared with the factorial moment. Integrating (t^{k-1}) and (t^{k-2}) now gives the displayed constants. The relative error is (O((1+\log k)^2/k^2)) for even k and (O((1+\log k)/k)) for odd k.

An independent midpoint quadrature (not used in the proof) gives actual-to-leading ratios approximately 0.94249 and 0.97050 at orders 60 and 61, and 0.99271 and 0.99646 at 200 and 201. The lower asymptotics and the uniform bound establish exact Gevrey order two under the convention ( |C^{(k)}|\le A B^k(k!)^s).

## Consequence for finite endpoint reconstructions

The degree (k-1) Taylor remainder at (0<a\le1) is bounded by (K a^k\Gamma(k)/(k\pi^k)). Thus truncating with k the closest integer to (\pi/a) gives a rigorously bounded error (O(a^{3/2}e^{-\pi/a})) as (a\downarrow0) by Stirling. This is an upper bound on the truncation error, not an asymptotic for that error. The old even/odd fold is quantitative: the parity of the order decides whether it reads the leading imaginary term or one term deeper in the real part. Smoothness has a factorial cost tied to the same π in the analytic folding kernel.


## The odd Borel singularity reads one derivative deeper

Let \(B_{\rm odd}(z)=\sum_{k\ {\rm odd}}c_k z^k/k!\). Along \(z=i\pi r\) for real \(r\uparrow1\), the odd asymptotic above gives
\[
\frac{d^2}{dr^2}B_{\rm odd}(i\pi r)\sim \frac{i\pi}{2}\log^2\frac1{1-r}.
\]
Indeed the terms after two derivatives are asymptotic to \(2i\pi(\log k)r^{k-2}/k\) over odd k. The sum of \((\log k)r^k/k\) over odd k is asymptotic to one quarter of the squared logarithm: sum first to \(1/(1-r)\) by integral comparison, use the half-density of odd indices, and bound the smoothing and the exponentially damped tail by \(O(\log(1/(1-r)))\). The odd part and its first radial derivative converge at \(i\pi\), unlike the divergent second derivative. For comparison Gauss's even asymptotic gives \(\frac{d}{dr}B_{\rm even}(i\pi r)\sim\log(1/(1-r))\). Thus the two rails share radius \(\pi\) but have different boundary regularity. Conjugation gives the companion law at \(-i\pi\).
