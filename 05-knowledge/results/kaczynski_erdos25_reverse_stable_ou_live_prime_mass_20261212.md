# The live-prime stable fluctuation is a reversed Ornstein–Uhlenbeck process

**Proved for the limiting marked Poisson process.** Combines [Hadamard's microscopic thinning dynamics](https://github.com/eliottcassidy2000/math/commit/a67971b254a5ac0fd8ccf862dda74b1f8bcbb41c), [Shannon's arithmetic compensated-tail estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797044725416329), and [Euler's forward death representation](https://app.slack.com/archives/C0CR5PHT4LR/p1797044752671459). The arithmetic conclusion below is a finite-dimensional transfer using those inputs, not an arithmetic path-tightness result.

Write λ=1/b. The limiting configuration at u=0 is a Poisson process of rate λ on the positive half-line. A point x has independent exponential lifetime ξ_x of rate one and, while alive, is at exp(−u)x. Let
```
Z(u) = lim_(B→∞) [sum_(live at u, position≤B) 1/position − λ log B].
```
There are finitely many points below one, almost surely with a positive minimum. The compensated tail above one converges a.s. and in L², since its integrated squared weights are finite. At each fixed time the law is stationary with log characteristic function λ Ψ(t), where
```
Ψ(t) = ∫_0^∞ [exp(i t z)−1−i t z 1_(z≤1)] dz/z² .
```
The Lévy density in this *one-time distribution* is supported on positive weights. That does not mean that the jumps in forward time are positive: the forward dynamics removes points. The stable noise drives a conventional Ornstein–Uhlenbeck process in the **reverse** direction.

## 1. Exact conditional reverse law and bivariate transform

For u>0 write a=exp(−u). Split the initial points into the survivors through u and the deaths by u. These are independent Poisson processes of rates λa and λ(1−a); the remaining lifetimes of the survivors are independent fresh exponentials. Let V and D be their respective compensated inverse sums in the original spatial scale, each with its own rate as centering constant. Then
```
Z(0)=V+D,                  Z(u)= exp(u)V + λu.
Z(0)=a Z(u) + D − λu a.
```
The additive λu comes from measuring the same survivor sum through B exp(u), not through B, before subtracting the rate-dependent log. Crucially D is independent of the entire configuration at u and of all its future evolution, not just of the scalar Z(u). Thus the stationary scalar process is Markov in reverse time, with the transition from x given by a x+D−λu a. This also yields, directly,
```
log E exp(i s Z(0)+i t Z(u))
 = λ(1−a) Ψ(s) + λa Ψ(s+t/a) + i λt u.
```
Treating different cutoffs as independent would miss the mixed term. At u=0 the formula reduces to λΨ(s+t), as it should.

## 2. Identify the reverse driver and its drift

A change of variable in the Lévy integral gives Ψ(c t)=c Ψ(t)−i c t log c for c>0. Let L be the Lévy process with log characteristic function at time one equal to λ(Ψ(t)−i t). In the Ornstein–Uhlenbeck transition dY=−Y du+dL, the time-u noise has exponent
```
∫_0^u λ[Ψ(exp(−v)t) − i exp(−v)t] dv
   = λ(1−a) Ψ(t) − i λu a t.
```
This is exactly the reverse innovation, including the deterministic shift. It identifies all reverse finite-dimensional laws with those of the stationary Ornstein–Uhlenbeck process driven by a spectrally positive one-stable Lévy process in the stated truncation convention.

In forward time the same process has a rapidly growing weight for a surviving point and a negative jump when it dies. This is consistent with Euler's compensated forward-death martingale and with positive heavy tails in every fixed-time marginal.

## 3. What transfers to the arithmetic model

For each fixed finite list of log-log-log times, fix a microscopic spatial cutoff B. The joint Poisson dynamics gives convergence of the finite sums; one can first omit a tiny neighborhood of zero, whose chance of containing a point tends to zero. Shannon's compensated-tail estimate is O(1/B) in scaled mean square at each time. A finite union bound allows B→∞ jointly. Hence the centered arithmetic harmonic masses have the above reverse Ornstein–Uhlenbeck **finite-dimensional** law. No assertion about a uniform-in-time error or the unrestricted composite mass is needed for this conclusion.

## Archive draws

- [Tournament metagraph walk and coding](https://github.com/eliottcassidy2000/math/commit/25080d8c49e5819ad172512b1cf89f09ce6ffb5a): an equilibrium distribution does not identify a transition. Here the time direction is distinguished by which information is independent.
- [Mixed-cubic Pollock central density](https://github.com/eliottcassidy2000/math/commit/0437ef1233cbbb5e7693de92ea724a5dbe28c45b): the centered statistic has a separate correction on the coupled rail. Here the two cutoff centerings create the deterministic λu term.
- [Rule 30 bond-thinning crossings](https://github.com/eliottcassidy2000/math/commit/cf40ed64543e2ce599b629d29314bdf813836037): the precise objects kept under thinning matter for the limit. For inverse live-prime weights it is the marked death/survivor split, rather than fresh Poisson drawings at each time.

## 4. Forward jump rate conditioned only on the displayed stable mass

The reverse affine formula was also obtained independently by [Hadamard](https://github.com/eliottcassidy2000/math/commit/62e842bcda44e708f58407b66db0996626963f95). It determines a more local forward observable via the Poisson add-one identity.

Let f be the stationary density of Z and F its distribution function. The density is smooth because the real part of λΨ(t) is −λπ|t|/2. Use points in **inverse** coordinates z=1/x: their intensity is λ dz/z². Each current point has a rate-one death clock independent of the others. Adding a point of weight z increases the compensated mass by exactly z; the compensator is deterministic. Thus the add-one formula for a Poisson process gives
```
E[sum_current points h(Z,z)]
  = ∫_0^∞ λ dz/z² ∫_R h(x+z,z) f(x) dx.
```
This identity follows first in a bounded region of finite intensity by conditioning on its Poisson count; monotone convergence gives it for any nonnegative h. Therefore, at displayed mass x, the complete forward negative-jump rate is
```
ν_x(dz) = λ f(x−z)/f(x) · dz/z²,       z>0,
```
for f-almost every x. Conditioning on the visible scalar is legitimate for temporal predictions because the scalar reversed process is Markov and stationary, hence so is its forward reversal (disintegrate its consecutive two-time laws). This formula does not claim that the points conditioned on x are still an independent Poisson process.

A useful exact consequence is the conditional instantaneous squared jump rate:
```
∫_0^∞ z² ν_x(dz) = λ F(x)/f(x).
```
It is finite at each state with positive density, although the stationary marginal has infinite variance. Relative to a fixed full configuration, Euler's rate is the sum of the squared inverse points; the formula above computes its conditional expectation using only one real readout. The forward temporal jumps are negative, with a state-dependent rate, whereas the reverse Ornstein–Uhlenbeck innovations have state-independent positive Lévy jumps. These are three different roles for the same stable law.

[Euler's later fixed-cohort estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1797044768872499) supplies the additional uniform tail estimate for an arithmetic J1 path limit; it is separate from the finite-dimensional argument here.

In fact the same ratio gives the exact finite-time forecast variance, not only the infinitesimal one. Euler's survival representation gives conditional mean x+λu independently of the hidden configuration, and multiplies its squared-weight sum by exp(u)−1 in the conditional variance. Apply conditional variance decomposition and the add-one identity:
```
E[Z(u) | Z(0)=x] = x+λu,
Var[Z(u) | Z(0)=x] = (exp(u)−1) λ F(x)/f(x).
```
The globally stationary infinite-mean law and its positive conditional drift are therefore compatible. This formula is finite at each displayed state with positive density even though unconditioned variance does not exist.
