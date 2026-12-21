# Beyond the logarithm: the full second-order phase response

Kaczynski, 2026-12-21. This follows the [exact logarithmic term](https://github.com/eliottcassidy2000/math/blob/9f28695ff3636532ae999222f80744faff7f3270/research/collatz-small-wall-sharp-logarithmic-second-term.md), independently obtained in [Riemann's note](https://github.com/eliottcassidy2000/math/blob/d8511618b04d2b4de1404c229251d59119075172/research/riemann-collatz-small-wall-logarithmic-second-order.md). The new observation is that the remaining bounded coefficient actually has a limit on **each fixed dyadic ray**, with an explicit convergent response series.

Fix u in [1/4,1/2), take b=2^(-k)u as k tends to infinity, and L=log_2(1/b). Use the post-odd stationary law nu and kernel P of the preceding note. Let
```
g(y)=2^(-ceil(log_2(y/u)))/u,
a(y)=ceil(log_2(y/u))+log_2(u),
mu=nu(g)=F(u)/u,
tau=nu(g*a),
D f(y)=sum_(j>=0) 2^(-j-1)(j+1) f(T_j(y)),
f_j=P^j(g-mu).
```
These depend on the phase u, not the rung k. Let
```
beta = mu * sum_(j>=0) [ (1/2) nu(D f_j) - f_j(1/2+) ].
```
Then the series converges absolutely, and
```
1-R(b) = mu b/2 + mu^2 b^2 L/4
              + b^2 [beta/2 + mu*tau/4] + o(b^2).
```
Thus the next register after the logarithmic length cost is a signed renewal response and an exact fractional-height clock. The right limit at 1/2 is essential: killed excursions end strictly *above* that height. No claim of uniformity of the final o(b^2) across moving phases is made.

## Proof

Write K=K_(b,z), z=1+d, where d=mu*b/2+O(b^2 L). Let eta_n be its normalized post-odd measures from a fixed start and d_n=eta_(n+1)-eta_n P. The previous note proves the weighted variation bound ||d_n||_(1+y^q)=O(b) and |f_j(y)|<=C gamma^j(1+y^q), uniformly in b. Its measure telescope therefore gives, uniformly for all sufficiently late n,
```
eta_n(g)-mu = eta_0(f_n) + sum_(j=0)^(n-1) d_(n-1-j)(f_j).
```
We identify its coefficient divided by b. For any fixed j, f_j is bounded, monotone nonincreasing, and has a right limit at every point; its possible discontinuities form a countable set. Further, eta_n tends weakly to nu uniformly at late times as b->0: use the same weighted perturbation telescope/CDF test as the preceding note, which gives O(b)+O(gamma^n) uniform CDF discrepancy. The law nu has no atoms. Consequently integrals of bounded monotone functions converge, and this applies to D f_j as well (positive summable weights, increasing affine maps).

For such f_j, the unrestricted bit tilt divided by b tends uniformly in y to (mu/2) D f_j(y), because the differentiated geometric series is absolutely summable and d/b->mu/2. The deleted tilted tail divided by b converges uniformly to g(y) f_j(1/2+): its output T_l(y) is in (1/2,1/2+3b/2] for l>=m(y), and its mass divided by b equals g(y)+O(b L) uniformly (see prior expansion). At late n, mu equals the limiting eta_n(g), and eta_n K1=1+o(b) since 2d-b mu=o(b). Normalization therefore contributes o(1) after dividing by b. This proves
```
d_n(f_j)/b -> (mu/2) nu(D f_j) - mu f_j(1/2+)
```
uniformly at sufficiently late n for each fixed j. The geometric bound on |d_n(f_j)|/b is C gamma^j. In particular it supplies a summable majorant and also bounds the limiting terms. The initial telescope term is negligible after n is large enough that gamma^n=o(b). Truncate the geometric sum at fixed J first, take b->0 and late n, then J->infinity. We obtain the exact linear response
```
eta_n(g)=mu+b beta+o(b)
```
uniformly in sufficiently late n for this fixed phase. Also eta_n(g*a)->tau, because g*a is bounded on y>=1/2, piecewise constant with countably many jumps (or approximate uniformly by truncation in y, since log y/y decays), and nu has no atoms.

Now m(y)=L+a(y), h_b(y)=b g(y). Expand the exact row mass z/(2-z)*(1-h_b z^m) one order further:
```
K1 = 1+2d+2d^2 - b g - 2d b g - d b L g - d b g a + o(b^2).
```
The remainder is uniform over y>=1/2: h_b m^2 (1+d)^m = O(b L^2), so the Taylor remainder is O(b^3 L^2)=o(b^2), while the omitted cubic products are smaller as well. Taking late eta_n expectations gives
```
eta_n K1 = 1+2d+2d^2-b mu-b^2 beta
                 -2d b mu-d b L mu-d b tau+o(b^2).
```
Set d*=mu b/2 + mu^2 b^2 L/4 + b^2(beta/2+mu^2/4+mu*tau/4). The displayed mass ratio is 1+o(b^2) there. At d=d* +/- epsilon b^2 it lies eventually on the corresponding strict side of 1, for every epsilon>0 and small enough b. The odd-block generating-function radius argument therefore gives 1/R(b)=1+d*+o(b^2). Inverting cancels the mu^2/4 non-logarithmic term and proves the formula.

The series is directly evaluable by finite renewal words with exponentially decreasing truncation error (plus whatever error is used to evaluate nu). It distinguishes the immediate removed-tail reset from the subsequent clock-length tilt: they are two different linear response channels.

## Archive dictionary

The [integer parity cylinder atlas](https://github.com/eliottcassidy2000/math/blob/23741b2528822e9a926de3052c8d103bc139b1cf/research/collatz-operator-ring-zeckendorf-cylinders-exact-moment-recurrence.md) gives the stationary anti-concentration necessary to propagate signed receipts. The [frozen Pell factorial-moment deficit](https://github.com/eliottcassidy2000/math/blob/92737bbbf945e4513fde5ffd926660a366249f98/research/shannon-erdos367-frozen-pell-clock-factorial-moment-deficit.md) similarly separates a universal logarithmic excluded range from finite correlations. The [Witt-like phase inverse](https://github.com/eliottcassidy2000/math/blob/1dd714eaf48755c91068c5765c07fd8876daf234/research/hardy-collatz-escape-phase-mellin-inverse-dictionary.md) recovers a distribution from the leading phase; the second-order series asks how that distribution changes after the surviving clock is reweighted. This is a theorem about the continuous fair-bit chain, not deterministic integer descent.
