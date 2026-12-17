# Logarithmic averaging removes the shell phase; ordinary averaging does not

The [log-periodic leading exponent](https://github.com/eliottcassidy2000/math/blob/863e533fe68af08ec39230cfd0b5336e61c692e9/research/circulant-shell-alias-log-periodic-leading-exponent.md) gives the normalized rare-alias cost for cyclic tournaments at order p^e. Write a=log p, c=2 sqrt(A B) in the notation of that result, and
```
R_e = -log Pr(alias beyond converse) / sqrt(e p^e)
    = F(e/2 + z_e) + o(1),
F(z)=c cosh(a dist(z,Z)),   z_e=(log_p(A/B)−log_p e)/2.
```
There are two inequivalent ways to average over the exponent e.

## The logarithmically weighted empirical law

Weight depth e by 1/e. The limiting law is F(U) with U uniform on the circle. In particular, on c<=y<=c cosh(a/2), its distribution function and mean are
```
Pr(F(U)<=y) = (2/a) arcosh(y/c),
E F(U) = 2c sinh(a/2)/a.
```
For a continuous test function phi, pair successive even/odd depths. Their phases differ by one half plus O(1/e), so they average the two translates of G=phi∘F. In the sum with weights 1/e the paired expression differs by o(log N) from the integral of that continuous periodic function at phase z_t against dt/t. Substituting v=log t makes this an ordinary time average on a circle, proving uniformity; the original o(1) error is negligible by boundedness and continuity. The distribution function follows because dist(U,Z) is uniform with density two on [0,1/2].

## Ordinary empirical laws keep the oscillation

If z_N tends to z modulo one along a subsequence, then the empirical law of R_1,...,R_N on that subsequence is the equal mixture of
```
F(z + Y/(2a))       and       F(z + 1/2 + Y/(2a)),
where Y has exponential density exp(−y) for y>=0.
```
Indeed, for e in [epsilon N,N] pair even and odd terms in the Riemann sum. Write x=e/N and use z_e=z_N−(log x)/(2a). Neglect the remaining fraction epsilon, then let epsilon decrease to zero and substitute y=−log x. The logarithm defining z_N repeatedly crosses every prescribed phase with step tending to zero, so this gives every subsequential law, by compactness of the circle.

Even the **ordinary mean does not converge**. Let Fbar(z)=(F(z)+F(z+1/2))/2. The mean along phase z is the continuous function
```
M(z) = integral_0^infty exp(−y) Fbar(z+y/(2a)) dy.
```
For Fourier index n, averaging over parity keeps just the even indices, and integrating against the exponential multiplies coefficient n by 1/(1−i pi n/a). The coefficient of F at n=2 is nonzero: direct integration over [−1/2,1/2] gives 2c a sinh(a/2)/(a²+16 pi²). Thus M is nonconstant. Uniform sampling of the depth and log-uniform sampling of the depth produce genuinely different summaries of the same leading exponent.

These laws average a rarity exponent across tournament sizes. They are not assertions about primes becoming equidistributed or about Mondrian layout.
