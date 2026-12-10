# A common offset preserves the Pell clock, but a common gain has a sharp bandwidth cost

December 10, 2026. A [shared additive calibration offset](https://app.slack.com/archives/C0CR5PHT4LR/p1796895577151039) leaves the exact-height Pell rate unchanged. A multiplicative calibration has a different effect: it changes the relative weights of the two competing integer jump counts. This interpolates between the exact Pell clock and the ordinary \(d^{-1}\) height scale, without introducing the low-height polynomial overlap of independent readout errors.

Observe the three exact marked heights at successive gaps \(d\) and \(\sqrt2\,d\), all multiplied by the same unknown \(G\), uniform on \([1,1+\tau]\), independent of the stationary Dickman path. This gain law is the same under the two time-arrow hypotheses; the decoder does not observe its realization. Let \(e(d,\tau)\) be the equal-prior Bayes error. For a fixed sufficiently small \(\tau_0>0\), uniformly for \(0\le\tau\le\tau_0\),
\[
 \log\frac1{e(d,\tau)}
 \asymp_\theta \frac{\log(1/d)}{d\sqrt{d+\tau}}\qquad(d\downarrow0).
\]
Thus a bounded positive gain bandwidth reduces the exponent from \(3/2\) to 1, while a bandwidth \(\tau=d^\beta\) gives exponent \(1+\min(\beta,1)/2\). When \(\tau=0\) use the deterministic gain 1.

## Necessary counts

On a packet possible in both explanations, take their gains g and g'. For successive observed heights x and y across h, write \(A=y-e^{-h}x\), \(B=x-e^{-h}y\). With k forward and \(\ell\) reverse jumps,
\[
 A\in[g e^{-h}k,gk],\qquad B\in[g'e^{-h}\ell,g'\ell].
\]
The total \(N=k+\ell\) must be positive at each edge: both innovations zero would force the observed heights to be zero, a null event. Positivity gives observation ratios between \(e^{-h}\) and \(e^h\), and adding the intervals gives \((1-e^{-h})(x+y)=N(1+O(d+\tau))\). Across the two edges therefore
\[
 |N_2-\sqrt2\,N_1|\ll(d+\tau)N_1 .
\]
The nonzero Pell norm gives \(|N_2-\sqrt2\,N_1|\gg N_1^{-1}\). Thus \(N_1\gg(d+\tau)^{-1/2}\), and all possible common-support heights are \(\gg d^{-1}(d+\tau)^{-1/2}\). The bounded gain changes the stationary height only by a bounded factor. The [stationary tail estimate](dickman_time_arrow_algebraic_marked_clocks_20261210.md) now bounds the overlap above by the required exponential. This argument needs only *one* jump somewhere on each edge across both explanations; it does not assume that mixing over gains preserves the singular no-jump sheets.

## Matching common-density packet

For \(\tau\le C_0d\) with any sufficiently large fixed \(C_0\), the [exact marked-clock lower bound](dickman_time_arrow_algebraic_marked_clocks_20261210.md) still applies by data processing: a random common gain cannot improve a decoder having access to the exact heights. That gives the required order in this parameter range.

For \(\tau>C_0d\), use bounded successive denominator ratios of Pell convergents to take positive integers \(N_1=q\asymp\tau^{-1/2}\), \(N_2=p\), with
\[
     |p/q-\sqrt2|\le \varepsilon_0\tau
\]
for an arbitrarily small fixed \(\varepsilon_0>0\). One may choose q in a fixed-factor interval beginning at \(B\tau^{-1/2}\) for large constant B; the Pell recurrence supplies a denominator there and gives error \(O(q^{-2})\). Prescribe \(k_1\) near \(q/4\), \(k_2\) near \(3p/4\), and \(\ell_j=N_j-k_j\). All four counts are comparable to q. On gap \(h_j\), place both innovation sums in the middle of their admissible intervals:
\[
 A_j=\frac{1+e^{-h_j}}2\,g k_j,\qquad
 B_j=\frac{1+e^{-h_j}}2\,g'\ell_j .
\]
Then the difference of the two observation heights is \((g k_j-g'\ell_j)/2\), and their sum is \((g k_j+g'\ell_j)\coth(h_j/2)/2\). There is one equality to make the middle height from edge 1 agree with the one from edge 2:
\[
 g\{k_1(C_1+1)-k_2(C_2-1)\}
 +g'\{\ell_1(C_1-1)-\ell_2(C_2+1)\}=0,\quad
 C_j=\coth(h_j/2).
\]
The coefficient of g has absolute value \(\gg q/d\) by the chosen unequal split ratios. At ratio \(g/g'=1\) the left side divided by g' is \(O(q(\varepsilon_0\tau/d+1))\), by \(C_j=2/h_j+O(h_j)\) and the convergent bound. Solving the linear equation changes \(g/g'\) from 1 by at most \(C\varepsilon_0\tau+Cd\). First take \(\varepsilon_0\) small and \(C_0\) large. Taking \(g'=1+\tau/2\) then puts both gains a fixed fraction of \(\tau\) from the endpoints of the allowed interval.

The resulting common observation triple has all heights comparable to \(q/d\). Both innovation sums are in the interior with margins \(\gg dq\). On an observation cube of side \(c d q\) and throughout a gain interval of width \(c d\) around each of the two chosen gains, all four margins stay positive with a fixed relative slack. Conditional on such a gain, the stationary density and the specified jump-packet densities have the common lower bound
\[
 \exp\!\left[-C_\theta\big((q/d)\log(q/d)+q\log(1/d)\big)\right]
\]
by the explicit density construction of the algebraic-clock note (the fixed-gain Jacobians are bounded). Integrating over the two separately available gain intervals costs only a factor \(\gg d/\tau\), and the observation cube volume costs only a polynomial in d. Integrating the minimum of the two resulting observed densities proves the matching lower bound.

The distinction is quantitative: common translation changes only the height origin, whereas allowing the competing explanations two nearby common gains fills a width-\(\tau\) interval in their effective jump-count ratio. The latter joins the physical width d in the Pell tolerance.
