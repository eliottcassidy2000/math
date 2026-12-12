# Exact quadratic transport and support at fixed laminar variance

[Euclid's Wasserstein-1 bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797050894888599?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) controls departure from the exponential. Here the quadratic metric has a different extremizer: the terminal-atom law from the [lower squared-tail frontier](https://github.com/eliottcassidy2000/math/commit/e51f91b637b55deea1b42331b2b2a11d08883775), not the first-jump law. It is the unique maximizer even in [Erdős's larger root-saturated class](https://github.com/eliottcassidy2000/math/commit/ddd307827c11944941f32acc39f6febe9715d235).

Let H be a nonnegative mean-one law with residual-life condition
```
          L(a)=E(H−a)_+ ≤ P(H>a) for all a≥0.
```
This is the root-only saturated packet law condition. Write d=2−E H² in [0,1] and Y for a unit exponential. Then the exact range in the closure of that class is
```
           1−sqrt(1−d) ≤ W₂(H,Y) ≤ sqrt(d).
```
For 0<d<1 the lower extremizer is uniquely 1−sqrt(1−d)+sqrt(1−d)Y. The upper extremizer is uniquely the law Z_d that keeps Y below t=−log d and collapses its whole last d of probability to its conditional mean t+1. The upper extremizer is also available in the closure of fully saturated packets. We make no claim that the lower extremizer is fully saturated.

Moreover any such H supported in [0,M] has **M≥1−log d**, with equality only for Z_d. Thus the same terminal law is both farthest in quadratic transport and optimal for a hard support budget.

## Quadratic coupling and why a finite collapse is impossible

The residual-life condition says L'(a)≤−L(a) almost everywhere. Since L(0)=1, it gives L(a)≤exp(−a), so H lies below Y in convex order. In particular E H²≤2 and, by [Strassen's martingale-coupling theorem](https://doi.org/10.1214/aoms/1177700153), there is a coupling with E[Y|H]=H. Its squared cost is exactly d. This proves the upper bound.

If equality holds, this martingale coupling is quadratic optimal and therefore the monotone quantile coupling. In one dimension quadratic optimality rules out a crossing: exchanging the two destinations of crossing pairs strictly lowers their total squared cost. The atomless exponential quantile then fixes how much of Y is assigned to each point and interval of H. Write the coupling as (Q_H(U),−log(1−U)) for uniform U. Where H has no atom, Y is a function of H, hence it must equal H by the martingale condition. At an atom m of H, the associated full interval of Y values is [a,b] and has conditional mean m.

Suppose that interval has finite right endpoint b. Since the exponential is diffuse and the atom has positive mass, m<b. The event H>m corresponds exactly to Y>b up to null sets. The martingale property gives
```
      E(H−m)_+ = E[(Y−m)1_(Y>b)] = exp(−b)(b+1−m)
                > exp(−b) = P(H>m).
```
This contradicts the very condition that characterized the root-saturated law. Hence the only possible atom comes from an infinite terminal interval. Off it we already proved H=Y; its probability and collapse cost must be d because the exponential tail has conditional variance one. Conversely the collapse giving Z_d is monotone and martingale, so pays exactly d in squared cost. It obeys the residual-life condition directly, since its stop loss equals exp(−a) for a< t and d(t+1−a) between t and t+1.

For the lower bound, Cauchy–Schwarz applied to any coupling bounds its covariance by sqrt(1−d): both means are 1 and the variances are 1−d and 1. Equality forces the positive affine map displayed above. This map satisfies the residual-life condition: below its lower support point the residual mean is 1−a≤1, and above it the residual mean is its exponential scale sqrt(1−d)≤1. Mixtures of the two endpoint laws retain the same mean, second moment, and residual-life inequalities. Quadratic transport varies continuously along the mixture (one can couple shared mass identically), so every intermediate distance occurs. At d=0 or d=1 both ends agree and the unique law is respectively exponential or unit.

## Hard support at the same variance

If support ends at M≥1 then also L(a)≤(M−a)P(H>a). Consequently L(a)/(M−a) is nonincreasing on [0,M), by differentiating where L is differentiable. Use the exponential bound through M−1, and this ratio bound after M−1:
```
 L(a) ≤ exp(−a)                  for 0≤a≤M−1;
 L(a) ≤ exp(1−M)(M−a)            for M−1≤a≤M .
```
Integrating yields E H²/2=∫L≤1−exp(1−M)/2. Equality in the integral forces the two displayed equalities by continuity, determining the unique terminal-atom distribution. In particular this support result does not need internal saturation or the squared-tail Bellman theorem. The proof concerns the tracked laminar load, not untracked overlaps or unrestricted Erdős #25.
