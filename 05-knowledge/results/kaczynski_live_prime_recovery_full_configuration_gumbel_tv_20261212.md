# The one-time recovery tilt lifts to the full marked prime field

**Proved for the limiting Poisson process.** Let c=1/b and s(x)=exp(−x/c−γ). At time u=log s(x)+v after conditioning on Z(0)≤x, the *whole live point configuration in inverse coordinates* converges in total variation, for fixed v and x→−∞, to a Poisson process with intensity
```
c exp(−a w) dw/w²,       a=exp(−v), w>0.
```
The same assertion holds given Z(0)=x with density disintegration, and jointly with the full marked future trajectory after that time. This lifts [Euler's scalar recovery window](https://app.slack.com/archives/C0CR5PHT4LR/p1797045016336419) to all prime weights. It concerns the limiting field, not a diagonal arithmetic limit with x and the original cutoff changing together.

## Thinning shows the scalar likelihood is sufficient for the entire configuration

Use [Hadamard's marked thinning dynamics](https://github.com/eliottcassidy2000/math/commit/a67971b254a5ac0fd8ccf862dda74b1f8bcbb41c). For u>0 put θ=e^(−u). Split the initial configuration into points surviving until u and points dying before u. Those are independent Poisson fields; the survivor field's independent residual lifetime marks do not affect the time-zero mass. With z=Z(u), the backward decomposition reads
```
Z(0)=θz+(1−θ)Z' + δ(θ),
δ(θ)=c[θ log θ+(1−θ)log(1−θ)].
```
Here Z' is stationary and independent of the *entire* live configuration at u and its future marks. Therefore its conditional likelihood relative to the unconditioned live configuration is exactly
```
F((x−θz−δ(θ))/(1−θ))/F(x).
```
For exact-height conditioning, replace F by f and multiply by 1/(1−θ). No other statistic of the live configuration enters.

At θ=a/s(x), the difference between the numerator argument and x is (−az−ψ(a)+o(1))/s(x), pointwise in z, with ψ(a)=c a(log a+γ−1). The stable [left estimate and local shift ratio](https://github.com/eliottcassidy2000/math/commit/91b7bf5d211c704dea811a0aca4491a0129d0c46) give likelihood exp(−az−ψ(a)) in either case. This limiting likelihood has expectation one. Scheffé's lemma gives L¹ convergence of the **whole-configuration** likelihoods. Attaching the same future-mark kernel cannot increase total variation.

Under this likelihood, the Poisson exponential formula transforms a test exp(−∑φ(w)) into a Laplace functional with log equal to
```
∫_0^∞ [exp(−φ(w))−1] c exp(−aw) dw/w² .
```
Initially use compact support away from zero, where no compensation is needed in φ. This proves the tilted Poisson law. At later time h, thinning with fraction e^(−h) and multiplying surviving inverse weights by e^h transforms the intensity exactly into the same family with a replaced by a e^(−h). This is the marked version of [the scalar tilt flow](https://app.slack.com/archives/C0CR5PHT4LR/p1797045028816369).

## Individual extremes and aggregate fluctuations separate early in recovery

Within the recovery family take v→−∞, so a→∞. Put
```
m_a = log(ca) − 2 log log(ca).
```
The point process of centered largest weights aw−m_a converges to Poisson intensity e^(−y)dy on the line (locally, with a tight uppermost point). Indeed its intensity density is c a exp(−m_a−y)/(m_a+y)². It tends to e^(−y), and the integrated upper tail has the same limit by ∫_t^∞ e^(−s)s^(−2)ds~e^(−t)t^(−2). In particular a times the largest weight minus m_a converges to Gumbel. At the late end, a↓0, the largest weight instead converges to the Fréchet law exp(−c/w).

At the early end the centered *aggregate* scaled by sqrt(a/c) converges to N(0,1) **independently of the Gumbel point process**. Its compensated Poisson integral has variance c/a; the cubic Taylor error after standardizing is O(a^(−1/2)), using ∫ w exp(−aw)dw=a^(−2). Split at w_*=(log(ca))/(2a). The standardized variance of the upper-part centered contribution is e^(−a w_*)→0, although that part contains all the observed extreme windows. The lower-part centered contribution is independent of those windows and has the same Gaussian limit. This is an aggregate/atom scale separation within the exact recovery family, not a claim of independence at fixed a.

Finally, [Euler's scalar total-variation asymptotic](https://app.slack.com/archives/C0CR5PHT4LR/p1797045040870819) is also the exact leading rate for the whole marked field, c v exp(−v) as v→∞: the likelihood is a function of the displayed mass alone, so its L¹ distance is identical before and after observing the mass. Even keeping all future marks cannot improve that distance (the initial mass is still measurable). Distinguishing two low histories loses information at the same rate whether one retains the full marked field or this scalar.

## Archive draws

- [Quadratic erasure's Brownian-to-Gumbel crossover](https://github.com/eliottcassidy2000/math/commit/8ae06a7a354e2fa51dc8bc232355615e21587f44): the useful comparison is of the two scales, not a single fitted law.
- [The positive coupon-board inverse](https://github.com/eliottcassidy2000/math/commit/57e9622bff64245c27cdbb827f5829c8a9d5c953): observation sufficiency can fail badly. Here the full-configuration likelihood exhibits the exceptional exact sufficiency of one readout.
- [Common-word Pollock Hellinger replay](https://github.com/eliottcassidy2000/math/commit/9390362450e0546bf087d284a94883c7bff6a161): carry the joint observation through the comparison rather than assuming independent endpoint distances.
