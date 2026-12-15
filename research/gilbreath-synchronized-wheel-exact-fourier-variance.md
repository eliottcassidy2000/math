# The synchronized prime-class transport has an exact Fourier variance

Use the [directed transport formula for the full wheel histogram](https://github.com/eliottcassidy2000/each-problem/blob/e4b67cfeeeccf8996988d014ef0f29f5ac3322de/gilbreath/synchronized-wheel-uniform-prime-mass-transport.md). For **any fixed odd squarefree** W>1 let δ=φ(W)/W and k=ω(W). Put a=(W+1)/2, let A_j be the unit indicator, and let P_j=Σ_(i=0)^j (A_(i−a)−A_i) be the cyclic prefix imbalance. The mean is μ=1−δ/2. The exact variance over all W cuts is
```
Var(P)=(2^k·δ−δ²)/4.
```
Consequently the sharp uniform-occupation wheel cost per gap, K=max(P−μ)/δ, satisfies
```
K ≥ [sqrt(1+(2^k−2)δ)−1+δ]/(2δ).
```
In particular this price grows at least on the order of 2^(k/2)/sqrt(δ) as the number of synchronized primes grows, even without finding the most expensive cut. This is a statement for each wheel; it does not give prime-class equidistribution uniformly as W grows.

**Exact spectrum.** With Fourier coefficients normalized by W, the transform of A at b is c_W(b)/W (the Ramanujan sum). At nonzero frequency 2t, permissible since W is odd, the difference and prefix multipliers have squared quotient
```
|exp(−2πi(2t)a/W)−1|² / |1−exp(−2πi(2t)/W)|²
 = 1/[4 cos²(πt/W)].
```
Also c_W(2t)=c_W(t). Group t by its reduced denominator q|W, q>1. Squarefreeness and CRT give c_W(t)^2=φ(W/q)^2. The sum of sec²(πu/q) over all u mod an odd q is q² (differentiate the equally spaced cotangent identity and evaluate at a half-turn; equivalently apply the product formula for sine at a half-turn). By Möbius inversion the sum over primitive u is J₂(q)=q²∏_(p|q)(1−1/p²). Parseval now gives
```
Var(P) = [Σ_(q|W) φ(W/q)² J₂(q) − φ(W)²]/(4W²)
       = [∏_(p|W) ((p−1)²+p²−1) − φ(W)²]/(4W²).
```
The product is 2^k Wφ(W), proving the formula.

**From variance to a particular cut.** The half-shift identity 2a≡1 gives P_(j+a)+P_j=2−A_(j+a): take first differences, then use the known mean μ to get the constant. If m=max(P−μ), this implies P−μ lies in [−m−1+δ,m]. For any mean-zero variable in this interval the variance is at most m(m+1−δ), by integrating (m−X)(X+m+1−δ)≥0. Invert this inequality and divide by δ to get the tariff bound. Since δ≥(2/3)^k, the square-root expression gives the stated growth order. For W=15,015 the exact peak calculation still gives the stronger numerical price 1033/64; the variance identity gives an all-wheel lower bound and exact fluctuation without searching maxima.

Exact integer replay verified the half-shift identity and variance on eight wheels with up to six primes, including W=255,255. No claim is made that a marked three-loss plateau or uniform actual-prime block exists on any of these wheels.
