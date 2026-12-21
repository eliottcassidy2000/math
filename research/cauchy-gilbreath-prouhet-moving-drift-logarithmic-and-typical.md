# Moving Prouhet drift: no gain in the polylogarithmic range

The [fixed-drift optimum](https://github.com/eliottcassidy2000/math/blob/a06f94a40bdf3c28f231f332e59f50135ce0824a/research/cauchy-gilbreath-prouhet-fixed-drift-global-minimum-five.md) remains the optimum even if the drift can depend on the number m of blocks within any prescribed power of log m. More precisely, for every fixed B>0, for sufficiently large m the unique minimum of the local physical scale `M*D_min(m,M)` over `3<=M<=(log m)^B` is M=5. The result uses the same six-cell collar, both complementary tapes, and a common starting phase. D_min is the exact odd dilation product from [Lagrange's formula](https://github.com/eliottcassidy2000/math/blob/d959a65b15945f143ae4654ece5147772e53d01a/research/lagrange-gilbreath-prouhet-fixed-drift-exact-dilation-exponent.md).

## The prime cutoff error is absolute, even when M moves

Set q=9M, let d=iM+a_i be a decorated block offset, and let p be a prime not dividing q. Certainly 0<=d<q. Choose k modulo q with kp=−1 modulo q. After dividing by q on the p-circle, the normalized start at d is
```
(kd/q + d/(pq)) mod 1.
```
It is at circular distance less than 1/p from the limiting point kd/q. Therefore the largest unmarked gap changes by at most 2/p in normalized units: shrink any empty arc by the perturbation at both ends and argue also in reverse. The two extended starts change the largest integer gap by at most one more. Write g(k,q) for the limiting largest gap in units of circumference 1. Since there are at most twelve starts, g>=1/12. The criterion that p is a bad prime thus lies between the endpoints `(m−3)/g(k,q)` and `(m+3)/g(k,q)`. In particular the undecided band about `m/g(k,q)` has width at most 72, **independent of M**.

Sum log p over the bad primes, ignoring the primes dividing q at cost O(log q). An endpoint band contributes O(log m) per class, since it has bounded length. Match the unit k's to prime residue classes b=−k^(-1) modulo q. If
```
Delta(X;q) = max_(y<=X, gcd(b,q)=1) |theta(y;q,b)−y/phi(q)|,
```
then, for X=12m+100,
```
log D_min(m,M) = m E(M) + O(q log m + phi(q) Delta(X;q)).
```
All constants in this inequality are independent of M and m. No prime-gap randomness assumption appears.

For q <= 9(log m)^B, [Siegel–Walfisz](https://pub.math.leidenuniv.nl/~evertsejh/ANT-Chapter11.pdf#page=2) gives a uniform o(m) error in this formula. Adding log M is negligible. The already verified strict global gap separating E(5) from every other E(M) now proves the claimed unique optimum over the entire moving range. This also applies when m ranges just over powers of two.

## Most much larger moving drifts fare worse

Fix epsilon>0 and A>0. By the maximum-over-endpoints form of the [Bombieri–Vinogradov theorem](https://pub.math.leidenuniv.nl/~evertsejh/ANT-Chapter11.pdf), choose B sufficiently large in terms of A. For Q tending to infinity with m and `18Q <= sqrt(X)/(log X)^B`, every M in [Q,2Q] except O_(epsilon,A)(Q/(log m)^A) of them satisfies
```
|log(M D_min(m,M))/m − E(M)| <= epsilon
```
for sufficiently large m. In fact summing the discrepancy terms above over the interval costs O(Q*m/(log m)^A), since q<=18Q; then apply Markov. The deterministic endpoint-band error is o(m) for every drift in the interval. The theta version follows equivalently from the psi version by removing prime powers: the total contribution is O(Q*sqrt(X)*log^2 X), absorbable by enlarging B.

The discrepancy estimate in the fixed-drift proof also gives `E(M)->E_infinity=(1/6)*sum_a integral_0^1 f_a(t) dt`: the ratio R there tends to infinity because any bounded R leaves only finitely many M. The same endpoint grid gives `5.0439 < E_infinity < 5.0514` (use endpoint maxima and round upward for the upper sum). Thus most drifts in the stated growing ranges have a strictly larger dilation exponent than 5's 4.427260..., but this does not exclude an exceptional moving sequence outside the polylogarithmic range. All conclusions are about a local residue certificate, not the existence of consecutive prime runs.
