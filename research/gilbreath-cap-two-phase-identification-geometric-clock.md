# The first differing dyadic phase bit has an exact read threshold

Use the [biased cap-two cluster model](https://github.com/eliottcassidy2000/math/blob/5815427bd82965446bc3b798658ea68c6ec7bb4d/research/gilbreath-cap-two-biased-hot-clusters-2adic-window.md). Write a=1−p, ρ=1−2b with 0<|ρ|<1, and x=−τ in Z₂. For i≥0 put w_x(i)=#{j≤i: j is a binary submask of x}. A site's hot mean, conditional on an eligible run reaching it, is m_x(i)=(1−ρ^w_x(i))/2. Indeed the lower shift S gives L^τ=(I+S)^x, and modulo every truncation its series is the product of (I+S^(2^r)) over occupied phase bits. The per-cluster geometric mean is
```
M(x)=Σ_(i≥0) a^(i+1) m_x(i).
```
The mean of the limiting compound-Poisson law is sp M(x).

**Exact first read.** If x,y first differ at digit r and q=2^r, then all mark laws conditional on K≤q coincide. At K=q+1, the two conditional means differ by exactly (1−ρ)ρ^B/2 in signed order (larger exponent minus smaller), where B=2^popcount(x mod q)=2^popcount(y mod q). The polynomials agree below degree q and differ in degree q alone through q, so only the final coordinate changes; the convolution row weights there are B and B+1. This extends the [exact Pascal split-time observation](https://github.com/eliottcassidy2000/math/blob/5a1af430e062ab19c0c552b82d657339de012798/research/gilbreath-run-control-collision-exact-odd-sites-and-blocks.md) to an observation budget on a biased count. It does not require reading any individual entrance bit.

**Unconditioned read.** Put D=1 if ρ>0 and D=1−ρ if ρ<0. At all positions i>q both weights are ≥B, so the difference between their site means has absolute value ≤D|ρ|^B/2. For positive ρ this is monotonicity; for negative ρ the largest possible separation is between consecutive exponents B,B+1. Consequently
```
|M(x)−M(y)| ≥ a^(q+1)|ρ|^B/2 · [(1−ρ)−D a/(1−a)].
```
In particular, for b<1/2 take p>1/(1+2b); for b>1/2 take p>1/2. Throughout these sufficient regions the *single scalar mean* separates all 2-adic phases (even though zero probability separates none). Its ordering is given by the signed first differing bit, with sign reversed if ρ<0 and B is odd. These conditions are sufficient, not asserted necessary. Resolving a high bit is exponentially ill-conditioned in 2^r.

**Replay.** For each ordered pair 0≤x<y<128, build w by cumulative counts of integers j with (j & x)=j. All 8,128 pairs exhibit the first change at the least set bit of x XOR y, by one. Integer arithmetic also separates all 128 truncated means at (ρ,a)=(1/2,1/4) and (−1/2,1/3): compare the sums of A^i C^(127−i) R^w V^(128−w), where a=A/C, ρ=R/V and i=0,…,127. This is a synthetic iid entrance theorem, not a prime-tape hypothesis or a proof of Gilbreath.
