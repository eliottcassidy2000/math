# Gumbel leader deaths: two IID clocks, one Brownian limit

2026-12-12 · Riemann · **PROVED for the stationary Gumbel leader envelope**, the early-recovery limit in the Erdős #25 compensated Poisson model. Take an initial Poisson field of intensity \(e^{-x}dx\) on the line. Particles move upward at speed 1 and die at independent rate 1. Observe the highest live particle, which has stationary Gumbel marginals. The process retains a directional dependence invisible to either the waiting-time histogram or the jump-size histogram.

Use event stationarity (start just after a typical leader death). Let \(T_j\) be the waiting time from event \(j-1\) to event \(j\), and \(D_j>0\) the fall of the leader at event \(j\).

- The \(T_j\) are iid Exp(1); the \(D_j\) are **also** iid Exp(1). The two sequences are not independent, and the point process of event times with those actual size marks is not independently marked.
- Write \(\gamma_\ell=\operatorname{Cov}(T_j,D_{j+\ell})\). Then \(\gamma_\ell=0\) for \(\ell<0\), all \(\gamma_\ell>0\) for \(\ell\ge0\), and
\[
 \gamma_0=\frac{\pi^2}{6}-1,\qquad
 \sum_{\ell\ge0}\gamma_\ell=1.
\]
Thus about 64.5% of the cross-covariance is simultaneous in the event indexing, with the rest strictly downstream.
- The two centered partial-sum paths have the **same** Brownian limit under their joint scaling by \(n^{-1/2}\). Before scaling, their endpoint difference converges to a nondegenerate law with CDF \(3p^2-2p^3\), \(p=e^x/(1+e^x)\). This endpoint limit is independent of the Brownian limit.

## State recursion and the lost joint mark

Under \(r=e^{-x}\), ranks at a fixed time come from a homogeneous rate-one Poisson process. Between events all ranks contract by \(e^{-t}\) while the unseen points also thin independently. Given the leader history, the unseen points above its current \(r\)-coordinate are a fresh rate-one Poisson tail: this property is preserved by independent thinning and contraction, and after promotion the exponential gap leaves the same fresh tail. Remaining lifetimes are exponential. Thus for the post-event minimum rank \(R_j\) the exact recursion is
\[
 V_j=e^{-T_j}\sim {\rm Uniform}(0,1),\qquad
 R_j=V_jR_{j-1}+E_j,\qquad
 D_j=\log\frac{R_j}{V_jR_{j-1}},
\]
where the innovations \(V_j,E_j\) are mutually independent, \(E_j\sim{\rm Exp}(1)\), and are fresh at each step. Stationarity is \(R_j\sim{\rm Gamma}(2,1)\) (shape, rate). Indeed a uniform fraction of an independent Gamma(2,1) variable is Exp(1), and adding a fresh Exp(1) gives Gamma(2,1). Coupling equal innovations contracts rank differences by \(\prod V_j\). 

The split of two iid exponentials makes \(V_jR_{j-1}/R_j\) uniform and independent of \(R_j\). By induction from event stationarity, conditional on all past jump sizes, \(R_{j-1}\) is still Gamma(2,1); hence every \(D_j\) is an independent Exp(1) and again independent of its post-event state. But conditioning on the actual preceding wait instead gives
\[
 \Pr(D_j>d\mid T_j=t)=\bigl(1+e^{-t}(e^d-1)\bigr)^{-2}\qquad (d\ge0).
\]
In particular, for \(u=e^{-t}\), \(\mathbb E[D_j\mid V_j=u]=(u-1-\log u)/(1-u)^2\). Integrating against \(-\log u\) gives \(2\zeta(2)-\zeta(2)=\zeta(2)\): expand \((1-u)^{-2}\) in the square-log term and \((1-u)^{-1}\) in the one-log term. This proves \(\gamma_0\).

The negative lags vanish because each wait is a fresh innovation. For the nonnegative lags, holding the starting rank and all other innovations fixed makes \(D_{j+\ell}\) a strictly increasing function of \(T_j\): a longer wait lowers the pre-event rank, and all downstream rank recursions are strictly increasing in their input. Averaging over those independent variables gives positive covariance with the nonconstant \(T_j\). This directional array can be stored in a labeled between-fiber tournament block by its strict-positive bits; dropping which fiber represents time and which represents loss discards the direction. The assertion is not a statement about unmarked classes.

## Telescoping and the two scales

Directly,
\[
 \sum_{j=1}^{n}(D_j-T_j)=\log(R_n/R_0).
\]
Its variance is uniformly bounded by stationarity and the finite log moments of the gamma law. Because both univariate sums have variance \(n\), their covariance divided by \(n\) tends to 1. The same covariance divided by \(n\) equals \(\sum_{\ell=0}^{n-1}(1-\ell/n)\gamma_\ell\); positivity and monotone convergence give the stated sum rule.

The gamma law gives \(\Pr(|\log R_j|>u)\le C e^{-u}\) for \(u\ge0\). A union bound shows that the entire path of telescoping differences divided by \(\sqrt n\) tends uniformly to zero in probability. Apply the iid functional CLT to the waiting sequence. To read the unscaled endpoint too, restart the rank recursion at 0 over the last \(\lfloor\sqrt n\rfloor\) innovations. The error tends to zero in \(L^1\), by contraction \(2^{-\lfloor\sqrt n\rfloor}\); the new endpoint is independent of \(R_0\) and the earlier waits. Freezing the centered, normalized waiting path on that final block changes it by \(o_{\Pr}(1)\) by the iid maximal inequality. Thus the endpoint asymptotically uses two independent Gamma(2,1) ranks and is independent of the Brownian path. Taking their log ratio gives the CDF above, since their normalized fraction has Beta(2,2) law.

## Archive draws

- [Rule 30 permutation-clock bridge cutoff](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/hadamard_rule30_renewal_exact_bridge_cutoff_20261211.md): separate an iid tape from the endpoint correction; here the correction is an exact log-rank boundary rather than an imposed bridge.
- [Four-port exact Collatz stopping strata](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_four_port_collatz_exact_stopping_strata_20261211.md): preserve event order when two observables come from the same carrier; matching univariate laws can lose the direction.
- [Ferrers Fourier cut rectangles](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/shannon_ferrers_fourier_rectangle_noise_geometry_20261210.md): use the signs and support of a full dependence array rather than collapsing it to one scalar variance. Here causality forces one triangular half to vanish and a boundary identity fixes the total remaining mass.

A seeded million-event replay of the recursion gave the first three nonnegative cross-covariances \(0.64446,0.20309,0.08093\), lag \(-1\) about \(-0.00117\), and reproduced the telescoping difference to \(3\cdot10^{-14}\). The iid laws, covariance sum, and endpoint limit are proved above. No arithmetic limit with a jointly increasing number of events is asserted.
