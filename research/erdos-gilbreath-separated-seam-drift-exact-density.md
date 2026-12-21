# Exact drift density for the separated-phase signed seam bank

[Gauss's endpoint rigidity](https://github.com/eliottcassidy2000/math/blob/bc86764cdf48be41554c91acef92e69e09dc9706/research/gauss-gilbreath-separated-phase-active-slope-endpoint-rigidity.md) gives the local criterion with independently chosen starting phases for all seams of both signs. After the forced odd primorial is removed, the density of allowed drifts is
```
log density = −(log 2)/2 · n/log n
              − ((log 2 + log² 2)/2 − π²/24) · n/(log n)²
              + O(n/(log n)³).
```
The same expansion holds if every unforced prime must remain active. This is a density over complete CRT periods, not an estimate of the first admissible drift.

## Exact CRT density

Let n be odd, and let P be the product of odd primes through (n+1)/2. Write the drift s=P m. The freely chosen multiplier's complete period consists of one full residue set mod each prime (n+1)/2 < p ≤ n. For such p, the active class count is 2p−n−1 by Gauss's inverse-drift interval (also at p=n). Including the inactive class, the count is 2p−n. Primes beyond n impose no conditions, and the allowed starting phase can be chosen separately for each seam via CRT. Thus the two density products have factors (2p−n)/p or (2p−n−1)/p. Their logarithms differ by O(log n), since the difference is at most a constant times the harmonic sum of reciprocals of successive positive values of 2p−n. In particular requiring all unforced primes active does not change either displayed term.

## Asymptotic expansion

Put f(x)=log((2x−1)/x). The inactive-allowed logarithm is the sum of f(p/n) on the upper half of the prime wheel, apart from the possible single endpoint prime costing O(log n). Truncate at x=1/2+(log n)^(-5). The dropped prime sum is O(n/(log n)^4) even counting all integer sites and bounding each term by O(log n). The dropped integral with measure dt/log t is also negligible. On the truncated interval, f is monotone with total variation O(log log n). Partial summation using the classical quantitative prime number theorem, for instance the error bounds from [Fiori, Kadiri, and Swidinsky](https://arxiv.org/abs/2204.02588), gives the integral of f(t/n) dt/log t with error smaller than n/(log n)^3. Expanding that integral gives
```
(n/log n) ∫[1/2,1] f(x) dx
 − (n/log² n) ∫[1/2,1] f(x) log x dx
 + O(n/log³ n).
```
The first integral is −(log 2)/2 by substitution. For the second, substitute u=2x−1 in the log(2x−1) term. One needs ∫[0,1] log u log(1+u) du = 2−2 log 2−π²/12, obtained by integrating the log series and splitting 1/[k(k+1)²] as 1/k−1/(k+1)−1/(k+1)². Subtracting the elementary integral of log² x leaves (log 2+log² 2)/2−π²/24.

The forced primorial contributes a distinct factor 1/P if sampling all drifts instead of multiples of P. This proof does not infer that any interval of length comparable to the inverse density contains a survivor, and it does not turn local admissibility into consecutive-prime realization.
