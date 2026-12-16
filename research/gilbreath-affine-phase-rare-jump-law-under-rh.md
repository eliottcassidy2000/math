# The terminal phase has rare downward jumps, not Gaussian fluctuations

Assume RH, as in the [density concentration proof](https://github.com/eliottcassidy2000/math/blob/7fbab88e5f10bce8aa37982acfe46108b167d59f/research/gilbreath-affine-phase-ratio-conditional-concentration.md). Let R(L) be the normalized two-phase affine ratio and set Z=log R(L)+4, with L uniform in [X,2X], L≡3 mod 8. Write ell=log X. The center is correct in density, but the variance has a different scale from a typical small deviation:
```
ell Var(Z) -> 2 sum_(s=2,4,6,...) a_s^2 ≈ 11.7388149,
a_2=log 3, a_4=log 5, a_s=log((s+1)/(s−3)) for s≥6 even.
```
For each fixed u>0 not equal to any a_s, the sharper rare-jump statement is
```
ell Pr(Z < −u) -> 2 #{s : a_s>u},      ell Pr(Z > u) -> 0.
```
There is also a growing-dimensional read: if u=u_X→0 and u ell/(log ell)^3→∞, then
```
Pr(Z<−u) ~ 4/(u ell),      Pr(Z>u)=o(1/(u ell)).
```
This is an RH-conditional statement about the distribution of local density ratios, not a prime occurrence law or a proof of Gilbreath.

## 1. Preserve the finite strong jumps and center only the long part

Use the [exact factor ratio](https://github.com/eliottcassidy2000/math/blob/6703ae7e5ab0d70d9f8b767d356bfca19bcd58e6/research/gilbreath-two-terminal-phase-affine-singular-series-ratio.md). Put K=floor(ell²), and let Y_K=sum_(s even,2≤s≤K) a_s 1_(L+s prime). The p-normalizations of these near factors cost O(K/X). For s>K the exact coefficient is −4L/[s(L+s)] up to O(s^−2+(L+s)^−2), so the total error there is O(1/K). The part s>X has uniformly O(1/ell) total using dyadic prime counting. The uniform pencil error is smaller.

The RH [Selberg integral input](https://www.research.unipd.it/retrieve/e14fb267-91dd-3de1-e053-1705fe0ac030/%5B10%5D.pdf#page=11) gives L² norm O(sqrt(t) ell) for ψ(L+t)−ψ(L)−t at integer lengths 1≤t≤X, with the norm over our sampled class. The bound for all integer starts follows from the integral bound, since integer-length ψ increments are constant between those starts; restricting to our residue class only multiplies the norm by a constant. Partial summation with w_L(t)=L/[t(L+t)] and the divisor log(L+t) turns the L² error beyond K into O(K^−1/2), including endpoint terms: the product weight has absolute derivative O(1/(t² ell)). Prime powers can be removed uniformly here. For each exponent a≥2 their spacing in [X,3X] is at least sqrt(X), so their total harmonically weighted contribution beyond K is O(ell/K+ell²/sqrt(X)), even bounding the normalized von Mangoldt weight by one. The deterministic long main term is 4−4 log K/ell+O(1/ell), uniformly over L. Consequently
```
Z = −Y_K + (4 log K)/ell + E_X,       ||E_X||_2 << 1/ell.
```
This is stronger than replacing the near terms by an error in mean absolute value. Those terms are exactly where the rare jumps live.

## 2. A first-moment prime input and a two-prime upper bound suffice near K

The fixed-class PNT gives Pr(L+s prime)=(2+o(1))/ell uniformly for our s≤K. For distinct even s,t≤K, the [Selberg two-prime upper sieve](https://www.impan.pl/shop/publication/transaction/download/product/109001?download.pdf#page=7) gives
```
Pr(L+s and L+t prime)
 << ell^−2 product_(p>2 dividing s−t) (p−1)/(p−2)
 << log(2K)/ell².
```
The residue-class restriction only costs a constant in the upper bound. The product estimate follows by Mertens, since the ratio between the factors and (1−1/p)^−1 has an absolutely convergent product. In particular this does **not** assume the twin-prime conjecture or independence of nearby primes. Since a_s=4/s+O(s^−2) as s tends to infinity through the even integers, diagonal terms give ell E[Y_K²]→2 sum_s a_s², and all cross terms cost O((log K)^3/ell²)=o(1/ell). The centered long part is o(ell^−1/2) in L², including its deterministic correction of size log ell/ell. This proves the variance formula, also using the [unconditional small mean correction](https://github.com/eliottcassidy2000/math/blob/7959fee206dc9b6bb0530dd506fee7922565b56d/research/gilbreath-phase-mean-inverse-log-cancellation.md).

For any finite cutoff M, two near primes occur with probability O_M(ell^−2). The fixed jumps through M therefore have one-prime masses of asymptotic size 2/ell apiece. The residual weighted sum from M<s≤K has second moment
```
O(1/(M ell) + (log K)^3/ell²).
```
Chebyshev, followed first by X→infinity and then by M→infinity, gives the fixed-threshold rare-jump law. Equivalently ell times the probability law of Z converges against continuous compactly supported tests on the real line away from zero to the discrete measure 2 sum_s delta_(−a_s).

For the moving threshold u, take M=ceil(eta^−3/u) for a fixed small eta>0. The residual beyond M is at most eta u except on an event of probability
```
O(eta/(u ell)) + o(1/(u ell)).
```
Here the weighted second-moment bound is used at threshold eta u, and the centered long contribution is negligible because u ell≫(log ell)^3. The chance of two primes through M is O(M² log(2K)/ell²)=o(1/(u ell)). The number of even s with a_s>(1±eta)u is asymptotic to 2/((1±eta)u), and all are through M. Summing the single-prime masses and letting eta→0 proves the 4/(u ell) law. On the positive side, Y_K≥0 and the deterministic shift is o(u); the L² bound for E_X gives the displayed smaller upper-tail probability.

As a consequence the earlier RH bound O(log log X/log X) on mean absolute deviation has the correct order. In fact the liminf of ell E|Z|/log ell is at least 8: integrate the moving-threshold lower tail from ell^(−a) to a slowly vanishing upper cutoff, for any 0<a<1, and use E Z=O(ell^−2) before taking a→1. The decomposition with K=ell² bounds the limsup by 16, using E Y_K~8 log ell/ell. To get the exact first absolute moment one must control the remaining fluctuations near the typical prime-gap scale more efficiently than the RH Selberg bound used here.

Archive draws: [Walsh ear-cut variance](https://github.com/eliottcassidy2000/math/blob/89f2dd5099dce68c605257e4a5bc164f7789762b/04-computation/tournament_ear_cut_walsh_variance_thm4115.py) motivates separating singleton and pair terms; [the square-triangular Pell selector](https://github.com/eliottcassidy2000/math/blob/89f2dd5099dce68c605257e4a5bc164f7789762b/01-canon/theorems/THM-3335-square-triangular-pell-markov-pythagorean-selector.md) suggests distinguishing the exceptional read from the generic branch; [Fibonacci/Berggren moving-owner obstructions](https://github.com/eliottcassidy2000/math/blob/89f2dd5099dce68c605257e4a5bc164f7789762b/01-canon/theorems/THM-3339-fibonacci-three-ray-berggren-transplant-and-moving-owner-obstruction.md) suggest using a threshold-dependent cutoff instead of permanently fixing the witness index.
