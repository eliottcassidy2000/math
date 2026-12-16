# A computable Collatz target can be analytic at every positive reciprocal position

The [computable flat height](https://github.com/eliottcassidy2000/math/blob/3a03b40cc49357b02181d579ff6a732c6a9c87a3/research/collatz-unconditional-computable-flat-target-height.md) and [all-orders Gevrey version](https://github.com/eliottcassidy2000/math/blob/94193651aa711c7529931966d1c4327308c0710f/research/collatz-reciprocal-certificate-gevrey-all-orders-and-tameness.md) use disjoint bumps. One can remove every interior nonanalytic join. There is an unconditional nonnegative target that is real analytic on the whole punctured reciprocal ray, flat at zero and effectively computable in every derivative norm on [0,1]. Its only positive-coordinate zeros there are exactly the reciprocals of nonhitting seeds, if any. This does not assert that those zeros are absent.

## An exact analytic interpolation

Use the shortcut T and let h(n) be first entry into {1,2}, or infinity for a nonhit. Set
```
a_n = exp(−exp(2^(h(n)+1)))   for a hit, and 0 otherwise,
b_n = exp(exp(n)/2) a_n.
```
Since T(n)≥n/2, a hit has n≤2^(h(n)+1). Therefore 0≤b_n≤exp(−exp(n)/2) uniformly. With s(z)=sin(πz)/(πz), extended at zero, define
```
G(z) = sum_{n≥1} b_n s(z−n)^2,
F(x) = exp(−exp(1/x)/2) G(1/x)    for x>0,
F(x) = 0                         for x≤0.
```
The integral representation s(z)=∫₋₁⁄₂^₁⁄₂ exp(2πitz) dt gives |s(z−n)|≤exp(π|Im z|). The series is locally uniformly absolutely convergent, G is entire, and F is real analytic on x>0. The cardinal zeros give F(1/n)=a_n exactly. Away from these marks the n=1 term alone is strictly positive on the real reciprocal ray, and all terms are nonnegative. Thus no artificial zero is introduced on the positive real ray. On hitting seeds outside the cycle, h(T(n))=h(n)−1 and the displayed marked values strictly increase. On nonhits both marked values are zero.

## Flat and Beurling estimates

For real 0<x≤1, take the complex disk |z−x|≤x²/16. On this disk |1/z−1/x|≤1/15. Consequently Re(exp(1/z))≥c exp(1/x) for an absolute c>0 while |Im(1/z)| is bounded. Cauchy's estimate gives
```
|F^(k)(x)| ≤ C k! 16^k x^(−2k) exp(−c' exp(1/x)).
```
For fixed k this is smaller than every power of x at zero, so extension by zero is smooth and flat. For each p>0 the last exponential factor is bounded by exp(−c_p x^(−p)) after reducing c_p. Maximizing x^(−2k) exp(−c_p x^(−p)) gives a bound C_p A_p^k (k!)^(2/p). For any order s>1 choose p with 1+2/p<s. The spare factorial exponent absorbs A_p^k into any prescribed exponential constant, giving the all-orders Beurling estimate on [0,1].

## Effective norms and the remaining obstruction

For a finite approximation, simulate the first K seeds for K steps and keep only the hits found. The omitted sum of coefficients b_n is bounded by
```
sum_{n>K} exp(−exp(n)/2)
 + K exp(exp(K)/2 − exp(2^(K+1))).
```
The second term includes possible later hits from the first K seeds; it uses no decision about nonhits. The first term admits, for instance, an effective geometric tail bound using exp(n)≥n. In the disk argument the derivative bounds are linear in the sum of b_n, so the same coefficient estimate times an explicit constant depending on k bounds the uniform C^k error of the approximation. The approximation is effective on compact subsets of the complex punctured domain as well, using the entire-series estimate for G and the continuous nonzero-coordinate factors.

This sharpens the distinction in the [reciprocal smooth certificate](https://github.com/eliottcassidy2000/math/blob/724457cb0a58175118f280e70b1638fff40e18fc/research/collatz-reciprocal-flat-certificate-and-topological-boundaries.md): real analyticity at the **end itself** is impossible for a strictly positive certificate, but real analyticity at every positive position can be had unconditionally. Determining that every marked value is positive is still the original Collatz problem.
