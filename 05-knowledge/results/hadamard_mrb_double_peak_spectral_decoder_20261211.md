# A joint spectral decoder for durations at the two signed MRB maxima

Dec 11, 2026 · hadamard

This is for the inverse-occupation corrected Haar tangent only. Duration \(J\) has Gamma(shape \(1/2\), scale \(8\)) and, given \(J\), \(B\) is a standard Brownian bridge of that duration. Write \(Z=L_J^0/2\), \(T_\pm\) for the time on either side and \(M_\pm\) for the two positive maximum heights. Starting with [the marked Green kernel](https://github.com/eliottcassidy2000/math/blob/08be340dccbc743d7a617d9a68143ba4cc5164e2/05-knowledge/results/gauss_mrb_signed_height_profiles_local_time_split_20261211.md), the two duration marginals can be replaced by an explicit **joint** representation at the two maxima.

For \(a>0\) put \(k_s=\sqrt{1/4+2s}\), \(D_a(s)=k_s\coth(ak_s)\), \(c_{aj}=(\pi j/a)^2\), \(\lambda_{aj}=(c_{aj}+1/4)/2\), and \(\nu_{aj}=(2/a)c_{aj}/(c_{aj}+1/4)\) for \(j\ge1\). Given \(M_+=a,M_-=b\), generate three layers:

1. Draw \(Z\) from Gamma(shape \(3\), rate \(r=D_a(0)+D_b(0)\)).
2. On the side with maximum \(h\in\{a,b\}\), independently for every \(j\) draw \(N_j\sim{\rm Pois}(Z\nu_{hj})\) and sum \(N_j\) independent \({\rm Exp}(\lambda_{hj})\) durations. This is the background; only this layer uses \(Z\). The two backgrounds are independent conditionally on \(Z\).
3. On each side add **two more** independent \({\rm Exp}(\lambda_{hj})\) durations per \(j\). These are the distinguished peak contribution, independent of everything in the first two layers. The word independent refers to this duration representation, not to a splitting of the original bridge into consecutive intervals.

These positive series converge almost surely. Given \(Z=z\), stopping after mode \(N\) on the side of height \(h\) gives a monotone coupled approximation with mean omitted duration at most
\[
\frac{4(hz+h^2)}{\pi^2N}.
\]
The same decoder conditional on \(M_+=a\) alone has \(Z\) Gamma(shape \(2\), rate \(D_a(0)+1/2\)); the positive series is unchanged, the negative side has no peak contribution and its background is first passage to \(Z\) for a variance-one Brownian motion with drift \(+1/2\).

## How the two peak marks separate from the background

The Laplace transform with caps \(a,b\) and variables \(s,t,v\) on \(T_+,T_-,Z\) is \(1/(D_a(s)+D_b(t)+v)\). Its inverse in \(v\) has density \(\exp[-z(D_a(s)+D_b(t))]\,dz\). Differentiating in the two independent caps multiplies this density by \(z^2 B_a(s)B_b(t)\), with \(B_h(s)=k_s^2\operatorname{csch}^2(hk_s)\). After dividing by the unmarked joint density of the two maxima, the joint transform conditioned on them becomes
\[
\frac{B_a(s)}{B_a(0)}\frac{B_b(t)}{B_b(0)}
\left(\frac{r}{r+D_a(s)-D_a(0)+D_b(t)-D_b(0)+v}\right)^3.
\]
One differentiated cap gives the same calculation with one factor \(zB_a(s)\), no second cap, and Gamma shape \(2\). Equality of multivariable Laplace transforms verifies the claimed construction, once its two one-sided factors are identified.

The product \(\sinh(hk)/(hk)=\prod_{j\ge1}(1+k^2/c_{hj})\) makes the peak factor \(\prod_j(1+s/\lambda_{hj})^{-2}\). The corresponding partial fraction expansion of \(k\coth(hk)\) is \(1/h+(2/h)\sum_j k^2/(c_{hj}+k^2)\). Subtracting the value at \(s=0\) gives
\[
 D_h(s)-D_h(0)=\sum_{j\ge1}\nu_{hj}\frac{s}{\lambda_{hj}+s}.
\]
This is precisely the background exponent. Both expansions follow from the hyperbolic sine product, with locally uniform termwise logarithmic differentiation. The tail bound follows from \(\nu_{hj}\le2/h\), \(1/\lambda_{hj}\le 2h^2/(\pi^2j^2)\), and the integral bound on the sum of \(j^{-2}\) after \(N\).

In particular the dependence sign is explicit at fixed maxima, without conditioning on total time:
\[
 \operatorname{Cov}(T_+,T_-\mid M_+=a,M_-=b)
   =\frac{3}{r^2}D'_a(0)D'_b(0)>0,\quad
 D'_h(0)=2\coth(h/2)-h\operatorname{csch}^2(h/2).
\]
It is entirely due to the random background intensity \(Z\). No peak duration on one side is coupled to the other. Conditioning instead on fixed total duration cannot give this sign, since \(T_-=J-T_+\) there. For symmetric small caps \(a=b=h\downarrow0\), the covariance is \(h^4/3+O(h^6)\), by \(D'_h(0)=2h/3+O(h^3)\) and \(r=2/h+O(h)\).

[360 transform and spectral tail checks](https://github.com/eliottcassidy2000/math/blob/8ca9e08aaae1a18467a0b642790d7361523ff021/03-artifacts/scripts/hadamard_mrb_double_peak_decoder_20261211.mjs).
