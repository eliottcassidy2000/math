# A single logarithmic saving suffices in the marked Chowla reduction

The [root-conditioned Chowla reduction](https://github.com/eliottcassidy2000/math/blob/795ad775e74b64bda13b8f2ffb7cdfef1b55d1ed/research/hardy-littlewood-twin-deficit-from-root-conditioned-chowla-level.md) assumed arbitrary log savings in a maximum over named roots. Keep its product cutoff and its squarefree gate, but record the actual cost of the possible square divisors of each modulus. This replaces arbitrary savings by one explicit estimate.

For odd q and a root r of n(n+2) modulo q, let M(q,r) be the maximum of the absolute centered prefix sum of lambda(n)lambda(n+2) on X<n<=t, n odd, n=r mod q, with X<=t<=2X. Here centered means comparing the sum to zero, not subtracting an estimated mean. Let M_q=max_r M(q,r), S_q=sum_r M(q,r). Retain either pair of exponent hypotheses from the original reduction: Dirichlet GRH and level theta>37/38, or a level arbitrarily close to one for unshifted Mobius plus theta>26/27. For some fixed sigma>0, either of the following shifted estimates at level theta suffices for the full twin-prime asymptotic:
```
(1)  sum_{q<=X^theta, q odd} S_q << X/(log X)^(2+sigma);
(2)  sum_{q<=X^theta, q odd} M_q << X/(log X)^7.
```
The exponent 7 in (2) is included: choose the Holder parameter 14/5, rather than 3. This does not change the required level theta itself.

## Keep the correct multiplicity

As in the cited proof write P=n(n+2), d=P/l, and
```
mu(d)=lambda(n)lambda(n+2)lambda(l) sum_{e^2|d} mu(e).
```
Use its unconditional divisor-moment argument to discard e>(log X)^K, then q=l e² fits inside the level with exponent slack. The hard product cutoff contributes only a factor 2 to the prefix norm. Upon regrouping by q, the number of possible e is at most
```
g(q)=2^(#{p : p^2 | q}),
```
not tau(q): mu(e) makes e squarefree. The root bank has size R(q)=2^omega(q) (including size 1 at q=1). The signed remainder is bounded by O(log² X) times sum g(q) S_q, or by O(log² X) times sum g(q) R(q) M_q.

## Charge the primes that genuinely cost an extra choice

All sums below are over odd q<=X^theta. For each fixed v>1 and theta<1, occupancy gives M_q<<X/q and S_q<<XR(q)/q. The multiplicative Euler majorants therefore give
```
sum g(q)^v S_q      <<_v X (log X)^2;
sum (g(q)R(q))^v M_q <<_v X (log X)^(2^v).
```
For the first bound, at a prime to the first power the only factor is R(p)=2; the square-divisor choices first appear at order p^(-2). For the second bound the first-power factor is R(p)^v=2^v. All higher-power local terms are O_v(p^(-2)), and Mertens's product bound for primes supplies exactly the indicated logarithmic upper exponents.

Apply Holder in the positive measure S_q or M_q. In case (1), the exponent of the final log factor relative to X is at most
```
2 - (2+sigma)(1-1/v) + 2/v = -sigma+(4+sigma)/v,
```
strictly negative for v>(4+sigma)/sigma. In case (2), it is at most 2-7(1-1/v)+2^v/v, negative at v=14/5 because 2^(14/5)<7. Both give o(X) in the exact determinant remainder. Ordinary fixed-modulus Chowla does not provide either moving-progression estimate. No shifted distribution claim is proved here.

This is the marked overlap principle at a prime power: a named root bit exists at every prime, but the extra gate for complementary-divisor square content opens only at the second power. Treating both as generic divisor-function multiplicity makes the hypothesis materially stronger than needed.
