# Exact residue density for separately phased signed seam charts

Use [Gauss's endpoint rigidity theorem](https://github.com/eliottcassidy2000/math/blob/bc86764cdf48be41554c91acef92e69e09dc9706/research/gauss-gilbreath-separated-phase-active-slope-endpoint-rigidity.md). For odd width n, set M=product of the odd primes p≤(n+1)/2 and write s=Mk. Among all integer multipliers k, the natural density for which all signed charts pass, each with its own starting phase, is exactly

    δ_n = product over (n+1)/2 < p < n of (2p−n)/p.

Indeed at each such prime the endpoints jointly exclude n−p nonzero slopes, leaving 2p−n residues including zero. Since p does not divide M, the same count applies to k. CRT makes the filters independent in one complete period; all larger primes and p=n when prime place no constraints. This is exact residue density, not a prediction of prime occurrence or a guarantee that the first survivor is near 1/δ_n.

## Asymptotic

    log δ_n = −(log 2)/2 · n/log n + O(n/log² n).

For f(t)=log(2−n/t), the sum over primes from a=(n+1)/2 to n is its Stieltjes integral against π; excluding a possible prime exactly at a changes it by O(log n). The [classical quantitative prime number theorem](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/) permits replacement by dt/log t: the error is bounded by O(n exp(−c√log n)) times the endpoint/variation bound O(log n). Replacing 1/log t by 1/log n adds O(n/log² n), since the integral of |f| is O(n). Extending the lower endpoint to n/2 adds only O(log n) before the denominator. Finally

    integral from 1/2 to 1 of log(2−1/u) du = −(log 2)/2.

Thus even after removing all forced prime factors, only exp(−(log 2/2+o(1))n/log n) of the drift multipliers survive. The local inverse interval is essential; counting only forced prime divisors would miss this entire cost.

## Finite check: exact first survivors

Compute forbidden slopes by 2vs≡±1 mod p for v=1,…,(n−p)/2. Scan positive k from 1 (or 2 when M=1 because s≥2) and stop at the first that avoids them. The smallest multipliers at widths 23,35,55,71,79,85,103,131,139,151 are respectively 19,36,24,128,1913,8,4819,35166,51611,1027. Widths 81,83,85,87 share exactly the same minimum drift 52,331,045,326,680,120, even though the forced primorial jumps at 85. This is an exact finite wheel calculation, not an asymptotic for the least survivor.
