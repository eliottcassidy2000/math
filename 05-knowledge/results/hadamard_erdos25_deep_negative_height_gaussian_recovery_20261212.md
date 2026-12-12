# Deep negative live-prime heights recover by a Gaussian clock

In the stationary compensated prime-edge limit let c=1/b be the Poisson weight intensity parameter, with Levy measure c dw/w^2 on w>0, and let Z(u) denote the harmonic height. The positive rare event is a [single growing prime followed by its death](https://github.com/eliottcassidy2000/math/commit/c181d60f4c093d12f3a99c044effa9826ab5b681). A deep negative observation has a different mechanism and an explicit recovery law.

Let x tend to minus infinity and put s=exp(-x/c-gamma), where gamma is Euler's constant. Then
\[
 \Pr(Z(0)\le x)\sim \frac{e^{-cs}}{\sqrt{2\pi cs}}.
\]
Conditioned on this event, s(x-Z(0)) converges to an exponential of mean one. On every fixed interval [0,U], in J1,
\[
 \sqrt{s/c}\,\bigl(Z(u)-x-cu\bigr)\ \Longrightarrow\ B(e^u-1),
\]
where B is standard Brownian motion, asymptotically independent of the initial undershoot. So a deep deficit produces no macroscopic one-prime shock: many depleted small weights recover collectively.

## The saddle and the undershoot

The Poisson exponential formula for the cutoff convention of Z gives
\[
 \psi(s)=\log\mathbb E e^{-sZ(0)}=cs(\log s+\gamma-1).
\]
For example, differentiation of the compensated Levy integral gives c(log s+gamma), and psi(0)=0. Under the tilted law dP_s=exp(-sZ(0)-psi(s))dP, the weights form a Poisson process of intensity c exp(-sw) dw/w^2, and their death marks remain independent Exp(1). This follows directly by inserting the tilt into the marked Poisson exponential formula; deterministic compensation terms cancel.

Under P_s the mean height is x=-psi'(s) and its variance is c/s. The rescaled centered height H=sqrt(s/c)(Z(0)-x) has Gaussian local limit with uniformly convergent densities. Indeed write v=sw and a=t/sqrt(cs) in its characteristic integral. The real logarithm of the modulus is -cs G(a), where
\[
 G(a)=a\arctan a-\tfrac12\log(1+a^2).
\]
The function is bounded below by a fixed multiple of min(a^2,|a|), giving an integrable dominating function in the Fourier variable t when cs>=1. The complex characteristic function tends pointwise to exp(-t^2/2) by its centered Taylor expansion. Fourier inversion gives the uniform convergence.

Transforming back on Z(0)<=x and substituting y=s(x-Z(0)) inserts the factor exp(psi(s)+sx)exp(-y)=exp(-cs-y). The P_s density at x-y/s is asymptotically sqrt(s/(2 pi c)) for bounded y, and is uniformly O(sqrt(s)). This proves the tail and the exponential undershoot by integration.

## Dynamic recovery

Conditioning the original law on the lower-tail event boosts the probability of any P_s exception by at most O(sqrt(s)), from the density change and the displayed tail. Let S_2=sum w^2 and w_max be the largest weight. Under P_s,
\[
 \mathbb E_s S_2=c/s,\qquad \mathrm{Var}_s(S_2)=2c/s^3,
\]
and Pr_s(sqrt(s)*w_max>epsilon) is exponentially small in sqrt(s), by the tilted Poisson intensity. Chebyshev and the O(sqrt(s)) change of measure therefore give s S_2 -> c and sqrt(s)*w_max ->0 in probability even under the original rare-event conditioning.

Given the entire initial configuration, the centered future increments are
\[
 Z(u)-Z(0)-cu=\sum_w w(e^u\mathbf1_{\{\xi_w>u\}}-1).
\]
This square-summable martingale has jumps bounded by e^U*w_max. After scaling by sqrt(s/c), its predictable quadratic variation is (s/c) times the integral of e^(2v) sum_w w^2 1_(xi_w>v) from 0 to u. Given the initial weights the mean bracket is (s/c)S_2(e^u-1), and its variance for bounded u is O_U((s/c)^2 sum w^4). This tends to zero since sum w^4 <= w_max^2 S_2. Bracket monotonicity gives uniform convergence on [0,U]. For any deterministic sequence of initial configurations satisfying these two bounds, the [martingale functional CLT](https://arxiv.org/abs/0712.1929) applies. Hence its conditional path law converges in probability to the same Brownian law under the rare-event conditioning. This also gives independence from every initial-information limiting observable, in particular the undershoot. The undershoot is negligible on the Brownian scale, allowing x in place of Z(0) in the centering.

All limits here are for the limiting random-bank process, with the original integer cutoff taken before x is sent to minus infinity.
