# Difference and reflected prime-pair models on the moving dyadic frequency window

Follow-up to the [signed prime band test](tournament_grh_signed_frequency_energy_20261208.md). The calculations below evaluate the deterministic conductor-local models, with the exact same moving Gaussian as the actual prime energy. No Hardy–Littlewood asymptotic for actual pairs is assumed or claimed.

Let \(V(u)=2^{-1/2}W(u/2)-W(u)\), \(W(u)=(1-u/2)_+-2(1-u)_+\), and
\[
\phi(y)=\phi_{t,\omega}(y)=\int g_{\sqrt t}(h)e^{-h/2-i\omega h} V(e^{-h}y)\,dh .
\]
The response is \(X^{-1/2}\sum_{p}\chi(p)\log p\,\phi(p/X)\), \(X=e^t\). At \(s=1/2+i\tau\) the Mellin transform is \(A(\tau)e^{-t(\tau-\omega)^2/2}\), where \(A(\tau)=(2^{i\tau}-1)M_W(1/2+i\tau)\). Write \(b(\omega)=|A(\omega)|^2/(2\pi)\).

## Both observers have bounded models

Define \(D_I(t)\) by keeping the exact prime diagonal of the band energy and replacing the real positive-difference pairs by the [conductor-local model](tournament_grh_prime_pair_model_original_window_20261208.md) \(X B_q(h)K(h/X)\) before height normalization, doubling, and band integration. Here \(K(v)=\Re\int_0^\infty\phi(u)\overline{\phi(u+v)}\,du\).
Next reflect the second endpoint of each pair as in the [marked mirror comparison](tournament_grh_mirror_gamma_energy_20261208.md). The exact reflected energy equals \(\epsilon{\cal E}_I(t)\), where \(\epsilon=\chi(-1)\). Its raw model \(S_I(t)\) replaces the full sum-gap pairs (including equal primes) by \(X B_q(h)L(h/X)\) with \(L(v)=\int_0^v\phi(u)\overline{\phi(v-u)}\,du\). This \(L\) is real by interchanging \(u\) and \(v-u\). Then
\[
\begin{split}
\lim D_I(t)&=\int_I b(\omega)[\log(q/(2\pi))+\Re\psi(1/2+i\omega)]\,d\omega,\\
\lim S_I(t)&=-\tfrac12\int_I b(\omega)\pi\,\operatorname{sech}(\pi\omega)\,d\omega .
\end{split}
\]
In particular the sum-gap route never needs a separate subtraction of an order-\(\log X\) main diagonal: its model is already bounded. This is **not** permission to omit equal-prime pairs from the actual reflected energy.

## Moving-window estimates

In log position put \(f=e^{x/2}V(e^x)\). It and its weak derivative vanish above \(\log 4\) and decay as \(O(e^{x/2})\) to the left. The analogous \(\phi\)-function is its convolution with the modulated Gaussian. Its exponentially weighted \(L^2\) norms and first derivative norms, with weight \(e^{\pm\delta x}\), are \(O(e^{\delta^2 t/2})\) for \(0<\delta<1/2\). Thus their squared tails for \(|x|>t/2\), including polynomial factors, are exponentially small for fixed sufficiently small \(\delta\). The prime number theorem with classical error and partial summation applies to the diagonal on \(|x|\le t/2\); on the tails a Chebyshev bound and partial summation suffice. Uniformly on bounded frequency intervals, the normalized diagonal is
\[
t\|\phi\|_2^2+\int_0^\infty|\phi(y)|^2\log y\,dy+O_{q,I}(\operatorname{poly}(t)e^{-c\sqrt t}).
\]

In the gap Mellin integral, move to \(\Re s=-\nu\) for small fixed \(0<\nu<1/4\). For the difference observer use the even real autocorrelation transform
\(\widetilde K(s)=\Gamma(s)\cos(\pi s/2)\int|\xi|^{-s}|\widehat\phi(\xi)|^2\,d\xi/(2\pi)\), extended analytically. The homogeneous Sobolev norm with Fourier weight \(|\xi|^{\nu/2}\) scales by \(e^{-\nu h/2}\) under the unitary dilation \(e^{-h/2}V(e^{-h}y)\). Transfer at most two dilation derivatives to the Gaussian coefficient; their weighted \(L^1\) norms are \(O_I(e^{\nu^2t/8})\). Thus log-frequency integration by parts and Cauchy–Schwarz give an \(O_I(e^{\nu^2t/4}(1+|\Im s|)^{-2})\) bound before the gamma-cosine factor. The original piecewise linear \(V\), extended by zero, has the needed fractional Sobolev norm for \(\nu<1\).

For the mirror integral, \(\int_0^\infty v^{-\nu-1}|L(v)|\,dv\) is bounded by applying the \(L^1\) convolution kernel \((2\cosh((x-y)/2))^{-1-\nu}\) to two log-position factors \(e^{-\nu x/2}e^{x/2}\phi(e^x)\). Each such \(L^2\) norm, also after up to two unitary dilation derivatives of \(\phi\), is \(O_I(e^{\nu^2t/8})\), by the same Gaussian transfer. For the convolution, simultaneously unitary-dilating both inputs dilates the output as \(L(e^{-h}v)\); so the two log derivatives of \(L\) have the same weighted \(L^1\) bound via Leibniz. Integration by parts gives \(\widetilde L(-\nu+i\tau)=O_I(e^{\nu^2t/4}(1+|\tau|)^{-2})\). The weighted log derivatives also justify the vanishing boundary terms. Both contour remainders are \(O_{q,I}(e^{-\nu t+\nu^2t/4})\) before the factor \(\sqrt{t/\pi}\).

The conductor series \(\zeta(s)\zeta(s+1)H_q(s)\) has residue \(-1/2\) at 0. For the difference model the double pole combines with the diagonal to cancel the full \(t\|\phi\|_2^2\). The pole at 1 for \(q=1\) vanishes for both observers because \(\int\phi=0\). For the mirror, \(\widetilde L(0)\) is regular, so only \(-\widetilde L(0)/2\) survives. In unitary log position this is the Carleman kernel, with multiplier \(\pi\operatorname{sech}(\pi\tau)\). The surviving difference form is the average of the two [archimedean conductor forms](https://arxiv.org/abs/math/9902080) as in the fixed-window mirror calculation. These self-adjoint form identities extend to complex \(\phi\), either by the Mellin calculation or by splitting into real and imaginary parts (the even real autocorrelation and the real symmetric Carleman form both split). In both observers, multiplying by \(\sqrt{t/\pi}\) and integrating over \(I\) now takes the Gaussian approximate identity in frequency. This proves the limits.

## What the arithmetic proof can and cannot ask for

For a certified band let \(C_I\) be its discrete actual zero mass from the signed prime band test. The two normalized actual-minus-model residuals tend respectively to \(C_I-D_I(\infty)\) and \(C_I-\epsilon S_I(\infty)\). Their difference is exactly the known model discrepancy in the limit, not something to be estimated statistically.

For zeta both [0,1] and [7,8] have no zero ordinate: see [finite verification](https://arxiv.org/abs/2004.09765) and the [zero table](https://www.lmfdb.org/zeros/zeta/). The difference residual tends to approximately \(+0.02733895\) on [0,1] and \(-0.00003201\) on [7,8]. The signs can be checked from the series \(\Re\psi(1/2+iw)=-\gamma_E-2\log 2 +\sum_{j\ge0}w^2/((j+1/2)((j+1/2)^2+w^2))\), which is strictly increasing for \(w>0\). An upper bound at 1 using \(1/(j+1/2)^3\) for \(j\ge1\) is below \(\log(2\pi)\); the first twenty terms give a lower bound at 7 above \(\log(2\pi)\). The reflected model is strictly negative on any nondegenerate band, so its normalized zeta residual is positive on [7,8] despite the negative difference residual for the very same actual energy. On [0,1] the reflected residual is approximately \(+0.00447283\).

Thus the sign is not an invariant of prime cancellation: changing which pairs are marked moves a known signed budget between the model and the residual. A sufficient arithmetic result is a **one-sided upper bound** \(O_{q,I}(1)\) for either normalized residual on all unit bands at exact dyadic stations. The other inequality is already forced by nonnegativity of the actual energy and the bounded model. Requiring \(o(1)\) against either continuous baseline contradicts the certified examples. The bounded residual estimate for general bands, and hence GRH, remain open here.
