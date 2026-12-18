# The exact Armstrong orientation bias persists in a growing wheel

Use the [two-digit carry chart and fixed-wheel product law](https://github.com/eliottcassidy2000/math/blob/2cf44411449af958cff90f788c4e32eb4f07a43b/research/riemann-armstrong-carry-wheel-product-law.md): n=a²+(at+1)², b=a(1+t²)+t. The asymmetry between n+2 and n−2 is not confined to modulus 3. Nevertheless **every common wheel containing 3 gives fewer forward than backward candidates in its local product**. In a wheel growing through the primes, the ratio tends to approximately **0.77719**. That ratio also holds for actual counts of wheel candidates in any fixed bulk radial/radix rectangle, even for a logarithmically growing cutoff small enough for that rectangle. No primality asymptotic is claimed.

## All the orientation factors

At 2 the factors cancel and at 3 their ratio is 4/5. For odd p≥5 the zero fiber is shared. The target −2 or +2 contributes p−χ(−1)−1−χ(∓2), where χ is the Legendre symbol. At split primes (p≡1 mod 4) these are identical. At inert primes the resulting forward/backward ratio of survivors is
```
(p²−p+χ(−2))/(p²−p+χ(2)).
```
So at p≡3 mod 8 (p>3) the factor is (p²−p+1)/(p²−p−1); at p≡7 mod 8 it is the reciprocal. The infinite ratio converges absolutely. Even if a wheel keeps every factor favoring the forward direction and none opposing it, the positive log correction is at most
```
Σ_(n≥11) 2/[n(n−2)] = 1/9 + 1/10 < log(5/4).
```
Thus no such wheel reverses the mod-3 sign. Multiplication through p≤200000 gives about 0.7771851; the absolute log tail is at most 1/(199999)+1/200000, by the same telescoping bound. This puts the ratio between 0.77717 and 0.77720 (rounded outward).

## Uniform candidate law in the bulk

Put R=√X. Fix 0<u<v<1, 0<r<s<1, and use the marked rectangle
```
R^u≤a≤R^v,        rR<at≤sR.
```
Let Q be any squarefree wheel and D_Q its exact local surviving proportion for the desired sign. For each allowed residue pair modulo Q, the inner t-count is (s−r)R/(Qa)+O(1) per eligible a. The harmonic sum on an arithmetic progression in [R^u,R^v] differs from (v−u)log R/Q by O(R^(−u)), uniformly in the progression, by comparison with its interval integral. The number of eligible a in that progression is O(R^v/Q+1). Summing over exactly D_Q Q² allowed pairs yields
```
count = D_Q (s−r)(v−u) R log R
        + O(D_Q [ RQ/R^u + R^v Q + Q² ]).
```
Thus the relative error tends to zero uniformly for Q≤R^c, with any fixed sufficiently small c>0 depending on u,v (for instance c<min(u,1−v,1/2)). The bound multiplies the error by D_Q itself; no lower bound on that potentially shrinking fraction is required. A primorial through z≤c' log R fits this restriction for small enough c', by Chebyshev's upper bound on the sum of log primes.

In this bulk region, √n/R=at/R+o(1) and log b/log X=1−(log a)/(2 log R)+o(1), uniformly. Sandwiched rectangles with endpoints tending to the desired endpoints therefore give the same growth result in the radial and radix coordinates, away from their boundary. Both orientations have the same bulk scalar other than D_Q. Consequently the Euler-product ratio above persists for counts in every such rectangle as z→∞ at the allowed speed. This extends the fixed-wheel statement; it does not cover primes surviving all sieving levels or the signed Hardy–Littlewood cancellation.

The [actual-prime upper bound](https://github.com/eliottcassidy2000/math/blob/cd2188ae38cea3efa5cc1a6b8c5712b9290b1d4f/research/littlewood-armstrong-two-digit-twin-erasure-log-saving.md) is a separate theorem. Its upper sieve does not identify the true prime orientation ratio.
