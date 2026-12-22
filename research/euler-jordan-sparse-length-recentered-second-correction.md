# Sparse certificate lengths: exact second correction and an expanded regime

Extend Gauss's sparse-length expansion (Slack 1797919031.478739). Fix c>=4; write m=cd, W=cT_d, V2=c sum_(j=1)^d j^2, s=n-W and M=n-W/2. For d->infinity and d=o(n^(4/9)), the exact bank coefficient satisfies

    a_c(n,d) ~ 2 M^(m-1)/[(m-1)!(d!)^c] exp(-m^2 V2/(24 M^2)).

This captures the entire half-boundary shift BEFORE expanding M. In the same regime it is equivalent to

    2 n^(m-1)/[(m-1)!(d!)^c]
      * exp(-mW/(2n) - mW^2/(8n^2) - m^2 V2/(24n^2)).

At d~u n^(2/5), the ratio to Gauss's first correction tends to exp(-13 c^3 u^5/288). The optional mark still has frequency 1/2. The result extends beyond this second crossover, up to the stated exponent 4/9.

## Proof

Let q=e^(-tau) with tau=m/M. Then tau*d=o(1). The product of independent geometric separator factors has log expansion

    log product_(j<=d)(1-q^j)^(-c)
      = -m log tau - c log(d!) + tau W/2 - tau^2 V2/24
        + O(tau^4 d^5).

It follows by expanding -log(1-e^-x)=-log x+x/2-x^2/24+O(x^4) uniformly as x->0. Now tau^4 d^5=O(d^9/n^4)=o(1) under d=o(n^(4/9)). The expected mass is

    m/tau - W/2 + tau V2/12 + O(tau^3 d^5)
      = s + O(d^4/n).

The std is asymptotic sqrt(m)/tau, i.e. order n/sqrt(d), because the variance is m/tau^2-V2/12+O(tau^2 d^5). The target displacement divided by the std is O(d^(9/2)/n^2)=o(1). The optional shift d+1 is also o(std).

Gauss's geometric local limit bound applies whenever tau*d=o(1). Explicitly on |theta|<=1/d each characteristic factor is bounded by (1+C theta^2/tau^2)^(-1/2), so after scaling by tau/sqrt(m) the minor and intermediate tails are uniformly integrable; away from this interval a positive fraction of the consecutive phases are bounded away from zero by the geometric sum, yielding (O(tau*d))^Omega(d). Relative to the local probability scale tau/sqrt(m) this is negligible for d->infinity (take logs and use tau*d=O(d^2/n), with d=o(n^(4/9))). The centered major-box expansion has third cumulant bound O(m/tau^3), so standardized error is O(1/sqrt(m)), giving Gaussian local probability tau/sqrt(2pi m) for either target.

In coefficient extraction q^(-s), the half-boundary contribution tau W/2 combines to exp(tau M)=exp(m). Stirling gives the first displayed formula, with a factor 2 because the optional q^(d+1) tends to one. Expanding log(M/n) to second order and replacing M by n in the quadratic correction makes error O(d^7/n^3)+O(d^2/n)=o(1). At d~u n^(2/5), mW^2/(8n^2) tends to c^3u^5/32 and m^2V2/(24n^2) to c^3u^5/72; their sum is 13 c^3u^5/288.

## Replay

For c=4, d=floor(.35*n^.4), exact BigInt coefficient ratios to the second expression at n=8000,18000,36000,80000 are 0.98161,0.98369,0.98512,0.98706. The ratios to first correction are 0.96891,0.96995,0.96994,0.97136. These are illustrative finite checks; the growing d local limit is the proof.

## Three archive routes

* [Erdos 935 reserve Bernoulli correction](https://github.com/eliottcassidy2000/math/commit/c3db72985fbe9031ef990f0604dde6cc711ba81e) shows a separate second-order correction after an explicit harmonic integral. Here the exact centered mass removes the first-order geometry before the quadratic term.
* [Partial wheel Bernoulli to Poisson correction](https://github.com/eliottcassidy2000/math/commit/7a9257e746684850f17b244f5999a3a3824050ca) retains the sign of discretization after preserving leading mean. Our second correction is also strictly negative.
* [March Todd class/Bernoulli cumulants](https://github.com/eliottcassidy2000/math/commit/a9aa5f539e6a8cdf72db216b7cb9474d43e1c126) supplies the exact Bernoulli power-series viewpoint. Here the absent cubic term is why recentering permits the wider 4/9 regime; this does not identify the tournament inversion distribution with the colored-partition model.

This is a marked robust-bank asymptotic, not an unmarked tournament count.
