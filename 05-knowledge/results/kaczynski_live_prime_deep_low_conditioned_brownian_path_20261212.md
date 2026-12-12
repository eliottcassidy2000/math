# A deep low live-prime height has a Brownian forecast path

**Proved for the limiting Poisson harmonic process.** This is the opposite extreme of [Hadamard's high single-prime path](https://github.com/eliottcassidy2000/math/commit/c181d60f4c093d12f3a99c044effa9826ab5b681). Let Z(u) be the stationary compensated inverse-live-prime process of intensity λ=1/b, with unit-rate independent lifetimes and the deterministic contraction from [the microscopic dynamics](https://github.com/eliottcassidy2000/math/commit/a67971b254a5ac0fd8ccf862dda74b1f8bcbb41c). Set s(x)=exp(−x/λ−γ), where γ is Euler's constant. For every fixed U>0, as x→−∞ the conditional path
```
sqrt(s(x)/λ) (Z(u)−x−λu),       0≤u≤U, given Z(0)=x,
```
converges in Skorokhod J1 to B(e^u−1), with B standard Brownian motion. The same limit holds given Z(0)≤−L as L→∞, with center −L+λu and scale sqrt(s(−L)/λ). This conditions the *limiting* path, not the original integer process at a moving threshold.

## 1. The left edge sets a different microscopic scale

Let f_c denote the density with log characteristic function c Ψ(t), from [the forecast note](https://github.com/eliottcassidy2000/math/commit/decceb243ac23437a0ce5e7311e3ea7d6bb9f96e), with Ψ(t)=−π|t|/2+i t(1−γ−log|t|). The classical one-sided stable density estimate is [Theorem 3.1 of Asymptotic properties of stable densities and the asymmetric large deviation problems](https://www.sciencedirect.com/science/article/abs/pii/S0167715202004030). In our convention, applying it to x/c−log c−1+γ gives, as x→−∞,
```
η_c(x) = c exp(−x/c−γ),
f_c(x) ~ sqrt(η_c(x)) exp(−η_c(x)) / (c sqrt(2π)).
```
Take f=f_λ and s=s(x); then η_λ=λs. For z≥0 the ratio f(x−z)/f(x) is bounded by C exp(−sz/2) uniformly for sufficiently negative x. Indeed the exponent difference is z/(2λ)−λs(e^(z/λ)−1), and both asymptotic prefactors have bounded relative errors throughout the entire lower half-line x−z≤x. For each fixed t≥0, f(x−t/s)/f(x)→exp(−t).

## 2. Conditional atoms have a concentrated square mass

At time zero let w_i be the inverse positions, with Poisson intensity λ dw/w², and S_r=∑w_i^r. The add-one identity gives for r>1
```
E[S_r | Z(0)=x] = λ ∫_0^∞ w^(r−2) f(x−w)/f(x) dw
               ~ λ Γ(r−1) / s^(r−1).
```
The two-distinct-points formula similarly gives
```
E[S_2²−S_4 | x]
 = λ² ∫∫ f(x−w−v)/f(x) dw dv  ~ λ²/s² .
```
Both estimates use the exponential domination from Section 1, followed by the substitution t=sw. Hence (s/λ)S_2→1 in conditional L², while (s/λ)² E[S_4|x]=O(1/s)→0. The latter bound makes the largest *rescaled* individual jump vanish in probability. This is the mechanism absent in the positive one-prime extreme.

## 3. Independent lifetimes make the Brownian clock explicit

Given the whole starting configuration, lifetimes ξ_i remain independent rate-one exponentials even after conditioning on Z(0). The centered forecast on [0,U] is the martingale
```
Z(u)−x−λu = ∑ w_i [exp(u) 1_(ξ_i>u)−1].
```
The series converges in square mean on each fixed window by the square sum. The rescaled martingale has predictable bracket
```
(s/λ) ∫_0^u exp(2t) ∑ w_i² 1_(ξ_i≥t) dt.
```
Its conditional mean given the weights is (s/λ)S_2(e^u−1). Its deviations tend to zero uniformly on the window: conditional on the weights, the variance of ∑ w_i² 1_(ξ_i≥t) is at most S_4, and integrating the resulting Cauchy–Schwarz bound controls the supremum of the bracket error. The large-jump Lindeberg term is bounded in expectation by a constant times ε^(-2)(s/λ)² E[S_4|x], since every jump before U is at most e^U sqrt(s/λ) times its initial weight. Thus [Rebolledo's martingale functional CLT](https://link.springer.com/content/pdf/10.1007/BF00587353.pdf) gives a continuous Gaussian limit with bracket e^u−1, i.e. the stated time-changed Brownian motion. The conditional formulas use the density-disintegrated version.

## 4. A threshold instead of an exact starting value

From the same density ratio and domination, F(x)~ f(x)/s(x). Consequently, given Z(0)≤−L, the overshoot s(−L)(−L−Z(0)) converges to Exp(1), by taking F(−L−t/s(−L))/F(−L). That overshoot is negligible at the larger Brownian scale, and s(Z(0))/s(−L)→1 in conditional probability. The exact-start path result then transfers by conditioning on Z(0) and using that convergence holds as x→−∞. Thus the whole deep negative excursion begins with a microscopic overshoot and subsequently shows a Brownian fluctuation, in contrast with the high excursion's surviving single particle.

## Archive draws

- [Eisenstein Jacobi sums for Pollock counts](https://github.com/eliottcassidy2000/math/commit/382621cd6a1a00b607ad388db3b1f2de677a3c61): separate repeated roots from distinct orbits. Here S_4 separates identical-atom pairs from the two-point Palm integral.
- [The depleted Kummer hyperplane](https://github.com/eliottcassidy2000/math/commit/44f555a07fab8ac8d4404bfffa27bd9f719990ec): a depleted carrier can require a different residual scale than a heavy one. That suggests contrasting the two height tails rather than reflecting the one-prime picture.
- [The AMM 12592 shell-imbalance module](https://github.com/eliottcassidy2000/math/commit/2fc531771a33021c6974859b665bb6d2a19cfd67): distinguish an aggregate cancellation from the remaining local weight. Here the aggregate center is fixed, while its conditional square mass still sets a nontrivial clock.

## Low-window area and maximum

The path convergence also gives explicit counterparts to the high-excursion area and peak laws. For the centered, scaled low forecast, its signed area on [0,U] tends to a centered normal with variance
```
2 ∫_0^U (U−t)(e^t−1) dt = 2(e^U−1−U)−U² .
```
Its maximum tends to |N(0,e^U−1)| by the Brownian reflection principle. Both follow by continuity of the integral and maximum at continuous limiting paths. These are low-start fluctuation statistics about the drift line, not the uncentered area of a stationary trajectory.
