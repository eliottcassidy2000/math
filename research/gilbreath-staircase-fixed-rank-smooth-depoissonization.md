# Conditioning on one central staircase rank removes exactly the clock mode

[Euler's binomial-clock regression](https://github.com/eliottcassidy2000/math/blob/1aa6b4224e3327c23deac5376ea2c460971e35cc/research/euler-staircase-smooth-binomial-clock-regression.md) identifies the rank-one term in the randomized smooth Gaussian field. It also describes the **actual central-rank law**, even though conditioning on an individual rank has probability tending to zero. The needed extra comparison is a pathwise Lipschitz estimate before conditioning, not convergence of conditional probabilities inferred from a joint CLT.

Write N=m(m+1)/2 and choose deterministic d_m with (d_m−N/2)/m→δ finite. Let Y_d(f) be the sum of f(i/m) over occupied lengths at step d of a uniform shortest path. For any fixed collection of smooth compact-bulk tests, the vector
```
Y_(d_m)(f) − (1/2) sum_i f(i/m)
```
converges jointly to a Gaussian with mean (4J_f/π)δ and covariance
```
C_fixed(f,g) = C_fair(f,g) − 2 J_f J_g/π²,
J_f=∫_0^1 f(x)x/sqrt(1−x²) dx,
```
where C_fair is the [reflected-log covariance](https://github.com/eliottcassidy2000/math/blob/d8e26c931ecb94fbc6eda5a0c47294eba17b251f/research/gilbreath-staircase-smooth-field-reflected-log-energy.md). In particular the most central rank removes exactly that one mode, without leaving an extra centering correction.

## A coupling that works even at one rank

On the same path, let D be the independent fair binomial clock. A single cover either inserts length 1 or replaces length i by i+1. Therefore for any Lipschitz f with f(0)=0,
```
|Y_d(f)−Y_D(f)| ≤ Lip(f) |d−D|/m.
```
The second moment of |d−D|/m is bounded for all central offsets |d−N/2|=O(m). Combined with the [global Cauchy variance estimate](https://github.com/eliottcassidy2000/math/blob/bdce81f69b3ac9129e5ac6ee0d043c4eefc2034c/research/gilbreath-staircase-macroscopic-smooth-gaussian-spin-transfer.md) at binomial time, this gives a fixed-rank variance bound C Lip(f)^2 uniform over those offsets, by the centered L² triangle inequality. It also bounds the change of the mean difference between clocks under replacing f by P by C Lip(f−P). Both statements avoid dividing by Pr(D=d).

## Match the conditional polynomial law to the unconditioned field

For a fixed odd polynomial P the [macroscopic spin proof](https://github.com/eliottcassidy2000/math/blob/bdce81f69b3ac9129e5ac6ee0d043c4eefc2034c/research/gilbreath-staircase-macroscopic-smooth-gaussian-spin-transfer.md) gives centered conditional cumulants of order r≥3 of size O(m^(2−r)). Its conditional mean μ_m(p) and variance v_m(p), at p=d/N, are polynomials of fixed degree with μ_m/m and v_m uniformly bounded over central p in a fixed compact interval. Their derivatives obey the same respective bounds there.

Set b_m=μ_m'(1/2)m/N and T_m=(D−N/2)/m. In centered L² the random conditional mean is b_m T_m+o(1): the Taylor remainder is O(m|D/N−1/2|²) and the tails outside a fixed central band are exponentially small. Likewise `v_m(d_m/N)−E[v_m(D/N)]=o(1)`. Therefore, writing `U_m(P)=Y_D(P)−E Y_D(P)`, ordinary total covariance and total variance give
```
b_m = Cov(U_m(P), T_m)/Var(T_m) + o(1),
v_m(d_m/N) = Var(U_m(P)) − b_m² Var(T_m) + o(1).
```
The term with fixed d has centered Gaussian subsequential limits whenever these variances converge, by the conditional cumulant bound and moment determinacy. Its mean relative to the fair mean is `b_m(d_m−N/2)/m+o(1)`. No assumption about a smooth conditional local limit is used here.

## Approximate, then identify

Approximate f in Lipschitz norm by odd polynomials P as in the spin proof (approximate f'(√y) uniformly on [0,1] by polynomials and integrate). Both at fixed rank and at binomial time the centered L² approximation error is O(Lip(f−P)), and the mean difference between the two clocks has the same control. At the binomial clock, Euler's exact covariance and the smooth field variance determine the limiting regression and variance residual. The displayed polynomial formulas thus place all subsequential fixed-rank polynomial Gaussian parameters arbitrarily close to `(4J_f/π)δ` and `C_fair(f,f)−2J_f²/π²` as P approximates f. The pathwise bound transfers the resulting characteristic functions to f, proving uniqueness and convergence. Linear combinations yield the joint result.

There is also a spectral way to see which Gaussian mode was removed. In x=sin θ with 0<θ<π/2, put `A_n(f)=∫_0^(π/2) f(sin θ) sin(nθ)dθ`. The reflected logarithm expands as `4 sum_(n odd) cos(nθ)cos(nφ)/n` in the integrable or Abel sense (subtract the two usual Fourier expansions of log-cosine differences). Integrating the two derivatives by parts yields
```
C_fair(f,g) = (2/π²) sum_(n odd≥1) n A_n(f) A_n(g).
```
Since A_1(f)=J_f, conditioning removes just n=1. This diagonalization retains the named clock rather than claiming all smooth modes persist unchanged. It concerns the uniform shortest-path model, not actual prime adjacency.
