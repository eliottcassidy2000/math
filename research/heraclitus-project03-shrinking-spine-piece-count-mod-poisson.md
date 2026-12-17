# The shrinking-spine piece count has a Gamma-corrected Poisson law

In [Erdős’s shrinking-depth crossover](https://github.com/eliottcassidy2000/math/blob/701ddf79750bc40da6fe485572e6a7f920049543/research/project03-marked-spine-shrinking-depth-crossover.md), let N_c count the positive pieces of the limiting partition, where c=2π²b. The limit defining this partition takes the read-bank limit first and the total threshold to infinity at fixed b second. Here c→∞ is a *third* limit.

The exact probability generating function is
```
G_c(z) = E[z^N_c] = [Σ_(k>=1) binom(2z,k) c^k/(k−1)!] / (2c+c²).
```
In particular E[2^(−N_c)]=1/(c+2). For large c, uniformly in a complex neighborhood of z=1,
```
exp(−2 log(c)(z−1)) G_c(z) = 1/Γ(2z) · [1+O(1/c)].
```
Consequently the number of pieces is asymptotically normal after centering by 2 log c and scaling by sqrt(2 log c). The first two moments retain an explicit correction:
```
E N_c   = 2 log c + 2γ−2 + O(1/c),
Var N_c = 2 log c + 2γ+2−2π²/3 + O(1/c).
```
This is a count of pieces after the rare-event scaling, not the size of the finite tree or the number of all prelimit jump points.

## Exact transform and a proof of the asymptotic

For an exchangeable n-part decomposition, multiply the crossover simplex density by z^n. The per-part factor h(a)=2(1−exp(−ca))/a has Laplace transform 2 log(1+c/u). The weighted exponential convolution therefore has transform (1+c/u)^(2z); subtract its unit point mass at s=0 and evaluate the density at s=1. Inversion of the binomial series on u>c gives the numerator (the series of continuous densities is locally uniformly convergent). Both sides extend to every complex z, since h is bounded on the unit simplex and the volumes give a factorial bound. At z=1 only the k=1,2 terms survive, and at z=1/2 only k=1 survives.

Writing the series in [Kummer notation](https://dlmf.nist.gov/13.2.E2) gives 2zc M(1−2z,2,−c), or 2zc e^(−c) M(1+2z,2,c) by [Kummer transformation](https://dlmf.nist.gov/13.2.E39). For a direct uniform argument, take K with Poisson mean c. The latter form equals
```
c/Γ(2z) · E[ Γ(K+1+2z)/Γ(K+2) ].
```
On K in [c/2,3c/2], the Gamma ratio is K^(2z−1)(1+O(1/c)) by uniform Stirling expansion near z=1. A Taylor expansion of K^(2z−1) about c, with E(K−c)=0 and E(K−c)²=c, gives c^(2z−1)(1+O(1/c)). The remaining Poisson tails are exponentially small, including against the ratio's fixed polynomial growth and at K=0. Division by 2c+c² proves the stated limit and uniform error. The analytic uniform estimate also bounds its first two derivatives on a smaller disk, so the mean and variance follow from the log derivative and ordinary generating-function to cumulant conversion: ψ(2)=1−γ and ψ₁(2)=π²/6−1. Evaluating z=exp(iu/sqrt(2 log c)) proves the normal limit by cancellation of the centered linear term.

The crossover from finite pieces toward fixed-depth Poisson–Dirichlet masses has two features: the count grows on a logarithmic scale, while the individual masses need not have their centers of mass on the same scale as their root marks. Compare the distinct [spatially marked mass law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/577c9aa18aa62378486e6af98f4e1703e93ace36/sources/heraclitus-project03-large-total-spatially-marked-pd-law.md). This note does not exchange any of the nested limits.
