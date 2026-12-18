# Erdős 50 finite-core tail: a second-order saddle

This refines [Neményi's sharp logarithmic cutoff](https://github.com/eliottcassidy2000/math/blob/05031dc561dcc697871ef17f16443c410f915e6f/research/erdos50-prime-core-sharp-tail-cutoff.md). Let T_Y be the independent-prime tail with increments B_p log(p/(p−1)), for p>Y and P(B_p=1)=1/p. Write V=Y T_Y, A=log Y. Uniformly for s asymptotic to c A/log A with fixed c>0,
```
log P(V ≥ s) = −s[log(s A)+log log(s A)−1] + o(s).
```
The new term accounts for concentration of the tilted prime inputs in a relative window 1/log(sA) above Y. It does not resolve the moving-window derivative obstruction.

Let K(t)=log E exp(tV). In windows t=2 log A+O(1), standard partial summation with the quantitative prime number theorem (classical de la Vallée Poussin error) gives
```
K(t) ∼ K'(t) ∼ K''(t) ∼ exp(t)/(t A).
```
Here are details of the reduction. The jump v_p=Y log(p/(p−1)) equals (Y/p)(1+O(1/p)). The Bernoulli log correction to the first-order sum, and its first two derivatives, is O((1+t)^2 exp(2t)/Y): expand the logarithm or differentiate it, and use Σ_(p>Y) p⁻²≤1/(Y−1). Replacing v_p by Y/p has an error bounded by the same expression. Thus the three sums are approximated by
```
∫_(1)^∞ f_j(t,u) du/[u(A+log u)],
f_0=exp(t/u)−1, f_j=u^(-j) exp(t/u), j=1,2.
```
Partial summation makes the classical PNT error O(poly(t) exp(t) exp(−c0√A)): the kernels divided by the prime variable and their derivatives have integrable tails, since f_0≪t/u for large u at fixed t, and f_j≪u^(-j). More explicitly for u≥2 one can use f_0≤(t/u)exp(t/2), f_j≤u^(-j)exp(t/2), and their derivatives have an additional 1/u factor times O(1+t). For 1≤u≤2 the integral is governed by u=1+v/t. On fixed v, exp(t/u)/exp(t)→exp(−v), and throughout this range the ratio is bounded by exp(−v/2). The u≥2 bounds give negligible contribution. The three asymptotics follow, uniformly for t in the stated window.

Choose t_* with K'(t_*)=s+s^(2/3). The estimate above and monotonicity first bracket it in t=2 log A+O(1), and then give
```
t_* = log(s A)+log log(s A)+o(1),  K(t_*)=s+o(s).
```
Chernoff at t_* gives the upper bound. Under exponential tilt by t_*, the variance K''(t_*)∼s, so the interval [s,s+2s^(2/3)] has tilted probability 1−O(s^(-1/3)). Undoing the tilt gives the matching lower bound with log penalty at most 2t_*s^(2/3)=o(s).

In particular if Y is set to α log(1/r)/(r log log(1/r)) up to integer rounding, and s=η rY, then with L=log(1/r) and c=αη the expansion becomes
```
log P(T_Y ≥ ηr) = −2cL + c[1−log(2c)] L/log L + o(L/log L).
```
This second-order form requires the indicated cutoff accuracy, not just relative 1+o(1). At the nominal transition c=1/2 the probability is larger than r by a factor exp((1/2+o(1))L/log L). Scope: independent tail in the negative-log totient model, not a proof of an Erdős 50 derivative claim.
