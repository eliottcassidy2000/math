# Erdős 50: the sharp tail scale for finite moving prime cores

Let X=Σ_p B_p log(p/(p−1)), with independent P(B_p=1)=1/p, the negative-log Schoenberg model for φ(n)/n (see [finite core test](erdos50-totient-tangent-test-and-gilbreath-dyadic-model.md) and [pinned problem](https://conjectures.io/problems/erdos50-erdos-50)). Write X_Y for the finite core and T_Y=X−X_Y. The earlier O(r) obstruction at Y≈4/r is only one-sided. The following tail calculation gives a two-sided test at an almost sharp cutoff.

## Sharp exponent at the transition

Put L=log(1/r). For any fixed α,η>0 and Y asymptotic to αL/(r log L), as r decreases to zero,
```
P(T_Y ≥ ηr) = r^(2αη+o(1)).
```
For the upper bound put V=Y T_Y. Each independent jump is at most 1 for integer Y, and its total expectation is O(1/log Y), from the prime number theorem by summing the bound O(t/log t) for prime counts over dyadic blocks. For t≥0, convexity gives exp(tu)−1≤u(exp(t)−1) for 0≤u≤1. Independence then gives E exp(tV)≤exp(M(exp(t)−1)), with M=C/log Y. At s=ηrY, apply Chernoff with t=log(s/M), giving exp(−s log(s/M)+s−M). Here log(s/M)=(2+o(1))log L, proving the upper bound.

For the reverse bound fix δ>0 and keep only primes Y<p≤(1+δ)Y. There are N asymptotic to δY/log Y, and each contributes at least 1/((1+δ)Y) when present, since log(p/(p−1))≥1/p. Take k=ceil((1+δ)s). The probability of exactly k selections among these primes is at least
```
binom(N,k) ((1+δ)Y)^(-k) (1−1/Y)^N.
```
Using binom(N,k)≥(N/k)^k gives its log as at least −k(log k+log log Y+O_δ(1))−O(1). Divide by L and let δ decrease to zero after taking the limit. This matches the upper bound. The factor 2 comes from both the rare-prime intensity and the number of selections required.

Consequently a bounded multiple of L/(r log L) cannot give probability o(r) at any tolerance η(r)r with η(r) tending to zero: use monotonicity of the tail in Y and compare with a fixed η having 2αη<1. Conversely let Y/(L/(r log L))→∞. At every fixed η>0, comparison to a sufficiently large fixed α gives probability o(r). One can also choose a vanishing η(r) by taking these fixed η in succession. Thus the logarithmic cutoff order is necessary and sufficient for this tail-discard approach.

## Exact finite reformulation at an interior point

Fix any such supercritical cutoff Y(r), for example ceil(L/(r sqrt(log L))). Then at any x>0 and any c≥0 the following are equivalent:
* The logarithmic Schoenberg CDF is differentiable at x with derivative c.
* For all fixed real a<b,
```
P(X_Y ∈ [x+ar,x+br]) / r  →  c(b−a).
```

For either direction, enlarge or shrink the endpoints by εr, compare the two variables on T_Y≤εr, and charge o(r) for failure. First take r to zero at fixed ε, then take ε to zero. In the direction from finite cores to differentiability use intervals with one endpoint x and the other x±r; the same sandwiches apply to half-open endpoints and show any endpoint contribution is negligible at the relevant scale. The log coordinate gives the corresponding statement for φ-ratios in (0,1). This replaces the infinite law by weighted moving subset-sum windows with a quantified sharp cutoff; it does not show that the resulting local limits cannot be positive.
