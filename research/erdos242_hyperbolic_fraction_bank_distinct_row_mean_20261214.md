# A hyperbolic fraction bank for distinct Erdős–Straus rows

**Proved, a mean for a marked family on primes.** The [variable-square sieve](https://github.com/eliottcassidy2000/abstract-structures/commit/bf44bb3e82da17ead005ecd1df8efd19881a125c) varies a collision-free square of divisor ratios with the residual. Replace that square by a larger hyperbola, where modular collisions are possible. Their *weighted expectation* is negligible. This recovers the full triangular logarithmic area for the row mean; it does **not** prove a stronger exceptional-set exponent, which needs information uniform over conditioning cells.

Fix A>0, 0<epsilon<1, 0<beta<1, L=log log X, M=(log X)^A, and M0=exp(sqrt L). Sample p≡1 mod 4 among primes in [X,2X]. Use m≡3 mod 4 in (M0,M], x=(p+m)/4. For each m take ordered, positive, coprime (s,t) with st≤m^beta and gcd(st,m)=1; demand st|x. As in the [rational-divisor criterion](https://github.com/eliottcassidy2000/math/commit/89824fd586a6af2f6b5c0c2b72af45c37b552c46), a prime q|x in the range exp((log X)^epsilon)<q≤exp(log X/L³) with q≡−t/s mod m makes xsq/t an allowed divisor of x² and certifies this row. Let R count distinct such m. Then
```
E R ~ (1−epsilon) C_* beta² A³ L⁴ / 6,
K0 = product_ell (1+ell^(-2)),
C_* = (K0/4) product_(ell odd) (1+(w_ell−1)/ell),
w_ell = [ell/(ell−1)] / (1+ell^(-2)).
```
Moreover, with probability 1−o(1) *every* certified m in this trimmed family has only one eligible triple (s,t,q). Collision-free squares s,t≤m^(beta/2) of the same maximum product give half the displayed leading mean.

## 1. Two ratios, the same residue and the same q

Put T=m^beta. If distinct reduced s/t and s'/t' coincide modulo m, their cross products U=s t', V=s' t differ by a nonzero multiple j m. Orient to U>V, so U≥j m and V≤T²/(j m), because UV=(st)(s't')≤T². For each U,V the number of representations is at most tau(U)tau(V)=m^o(1). Weight each collision by 1/phi(lcm(st,s't')). This is bounded by m^o(1)/sqrt(UV), since lcm≥max(st,s't')≥sqrt(UV) and n/phi(n)=n^o(1). The total weighted collision mass at m is therefore at most
```
m^o(1) sum_(1≤j≤T²/m) sum_(1≤V≤T²/(jm)) (jm V)^(-1/2)
   ≤ m^o(1) (T/m) log(2m) = m^(beta−1+o(1)).
```
There are no terms if T²<m. The same estimate applies with the ratios reversed. Siegel–Walfisz sums q in the common residue class with reciprocal weight O(L/phi(m)) uniformly. Thus the expected number of such collisions over all trimmed residuals is o(1) since beta<1.

## 2. Different auxiliary primes, the same row

For h=st the number of coprime ordered placements is 2^omega(h). The double sum of these placement weights over h,h'≤T, divided by phi(lcm(h,h')), is O((log(2T))^8). Discard the product restrictions prime by prime: at each ell≤T the two exponents are zero or positive, and placement weight is 1 or 2 respectively. The local term is 1+8/ell+O(ell^−2): at maximum exponent 1 the three nonzero pairs contribute 2+2+4, and all higher maxima contribute O(ell^−2). Mertens' bound gives the estimate. The two q's have total reciprocal weight O(L²/phi(m)²) for each pair of ratios. Summing gives O(L^10 sum_(m>M0) 1/phi(m)²)+o(1)=o(1).

For these calculations and the first moment, transfer from formal prime densities to actual sampled primes by the same [Bombieri–Vinogradov moment argument](https://github.com/eliottcassidy2000/math/commit/77cd1dc1b9ddf80b97640cfb9d0a9d0f86e1bd3d). The modulus is 4 times a small-divisor lcm (at most M^(2beta)) times one or two q's; all are in the range X^o(1). A given modulus identifies the auxiliary prime factor(s) since they exceed every small-divisor lcm. The remaining multiplicity, for row and ratio choices, is at most a fixed power of log X, absorbed by the arbitrary BV exponent. All classes are reduced by gcd(st,m)=1 and q>m; p≡1 mod4 is compatible with 4st|p+m. Normalizing by the actual number of sampled primes induces only a negligible error by the prime number theorem in the fixed mod-four class. In the one-q case, different ratios contribute a joint condition only if they have the same residue. In the two-q case no row coincidence is assumed free. These estimates bound the expected excess of raw triples over distinct rows by o(1), also giving the probability claim by Markov.

## 3. Harmonic mass

For fixed m let K(m)=K0 product_(ell|m)(1+ell^−2)^−1. The sum of 2^omega(h)/phi(h) over h≤T coprime to m is
```
(K(m)/2) log² T + O(log(2T) (log log(3m+6T))^C)
```
with an absolute C (or replace the double logarithm by 1+log log). To see this, convolve the coefficients d(n)/n with a correction g_m. At ell∤m the correction polynomial in z is (1−z/ell)^2(1+2z/((ell−1)(1−z/ell))); its value at one is 1+ell^−2. At ell|m the correction is just (1−z/ell)^2. The absolute sum of g_m weighted by 1+log² n is O((1+log log(3m))^C): the unexcluded local factors contribute convergent sums, while the excluded factors use sum_(ell|m)1/ell, sum_(ell|m)log ell/ell, and sum_(ell|m)log² ell/ell. Split at log(3m) and use the elementary prime-harmonic bounds; above that split, sum_(ell|m) log ell≤log m controls the tail. Apply sum_(n≤U)d(n)/n=log² U/2+O(log(2U)), and expand log(T/d); the correction tail for d>T is absorbed by its log² weight. For the square claim the two-variable correction against 1/(st) has the same total mass K(m): at each ell remove the factors (1−z/ell)^−1(1−w/ell)^−1 from the local sum over coprime exponents, using no positive exponents if ell|m. The resulting polynomial again has absolutely summable log moments with the same poly-double-log bound. Two ordinary harmonic sums then give K(m) (beta log m/2)² plus a one-log error, instead of the hyperbola's K(m)(beta log m)²/2.

Finally K(m)/phi(m)=K0/m product_(ell|m)w_ell. Expanding the product over odd squarefree divisors and summing the harmonic progression m/d≡3d^−1 mod4 gives sum_(m≤U,m≡3 mod4)K(m)/phi(m)=C_* log U+O(1): the expansion coefficients at primes are w_ell−1=O(1/ell) so the weighted logarithmic tails converge. Partial summation yields the integral of (log m)², namely (C_*/3)(A L)³+O(L²), with the lower trim contributing o(L³). The q harmonic sum is ((1−epsilon)L−3 log L)/phi(m) up to uniform negligible error as in the [single-antipode mean](https://github.com/eliottcassidy2000/math/commit/77cd1dc1b9ddf80b97640cfb9d0a9d0f86e1bd3d). Inserting the hyperbolic or the square area gives the two stated means.

The gains here are for an average over p. In particular the inverse-lcm weight bounding collisions does not bound the collision loss *inside each fixed conditioning cell*, so one cannot substitute this larger mean into the existing exponential sieve without additional work.
