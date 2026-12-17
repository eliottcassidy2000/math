# Critical dyadic pair–pair energy: sharp near-square-root recovery

The [dyadic pair–pair Green energy](https://github.com/eliottcassidy2000/abstract-structures/blob/fbb3869bcf3245ddfadaa2edbd8728ec645c7b5c/abstract-concepts/hardy-littlewood-dyadic-pair-pair-green-energy.md) gives one nonnegative observation per block, with cube-root discrepancy recovery. One can preserve the same format (one total-mass square plus a signed, bounded periodic pair–pair kernel) and improve its sharp exponent to essentially 1/2. There is also a universal obstruction to removing a full logarithm within this format.

## Kernel and theorem

Let μ be positive on the unit circle with total T, and fix the expected mass T_*>0. Fix b>1. Set
```
w_k = 1/[k log(e k)^b], k≥1,
K_b(u) = 2 sum_(k≥1) w_k cos(2πku),
E = (T−T_*)² + ∫∫K_b(u−v) dμ(u)dμ(v).
```
The kernel series converges absolutely and uniformly, so its evaluation on atoms, including the diagonal, is legitimate. Its zero mode vanishes. The quadratic term is 2∑w_k|μhat(k)|² and is nonnegative. For E small the uniform arc discrepancy from T_* times arc length is
```
O_b,T*( sqrt(E) [log(e/E)]^((b+1)/2) ).
```
This order is sharp, even for smooth measures of total T_* whose densities are uniformly bounded above and below by positive constants. As b decreases to 1, the logarithm exponent decreases to 1.

For the twin test, let μ be the measure for the dyadic log block in the linked paper: put weight (log p)²/p on the phase of each twin start p, and set T_*=2 C₂ log 2. If these energies tend to zero, the arc bound and blockwise Abel summation give the twin asymptotic and therefore the triangle-deficit condition, exactly as in that paper. Conversely the asymptotic gives uniform block discrepancy o(1) by partial summation; hence every fixed nonzero Fourier coefficient tends to zero, and bounded mass and summability of w_k give E→0. The diagonal is at most ||K_b||∞ max_p w_p^(atom) times the block total, and tends to zero in the arithmetic application even by the trivial count bound. The weighted four-prime cancellation itself remains open.

## Local inverse

Let F be the periodic primitive of μ−T du with mean zero. Its Fourier coefficient at k≠0 is μhat(k)/(2π i k). It can drift downward no faster than T; at atoms take both one-sided values. Convolve with a smooth nonnegative one-sided unit-mass bump of width δ<1/4 on the circle, taking each orientation separately. Fourier Cauchy–Schwarz bounds each averaged value by
```
C sqrt(E) [sum_(k≥1) log(e k)^b/k · |ψhat(δ k)|²]^(1/2)
  ≪_b sqrt(E) [log(e/δ)]^((b+1)/2).
```
Indeed the part through δ^−1 is bounded by the integral of log(e x)^b/x; above δ^−1 rapid decay gives O(log(e/δ)^b) by dyadic subdivision. Since F(x+s)≥F(x)−Ts and F(x−s)≤F(x)+Ts, the two orientations bound |F(x)| by this expression plus Tδ. Choose δ=sqrt(E) (and take a limit if E=0). Every arc discrepancy is the difference of two one-sided primitive values plus at most |T−T_*|.

## Sharp examples, and a barrier for every summable spectrum

For any positive summable w_k define
```
S_N = sum_(1≤k≤N) 1/(k² w_k),
F_N(u)= (c/N) S_N^−1 sum_(1≤k≤N) cos(2πk u)/(k² w_k).
```
Its mean is zero, F_N(0)=c/N, and |F_N′|≤2πc since all coefficients before the cosines are nonnegative and all frequencies are ≤N. For small fixed c the smooth density T_*+F_N′ is positive. Its energy is precisely a fixed constant times (c/N)²/S_N, by Fourier orthogonality. Since F_N has mean zero its maximum supplies an arc discrepancy at least c/N. For w_k as above, S_N is of order (log N)^(b+1), proving sharpness of both displayed exponents.

For arbitrary positive summable weights one always has S_N/(log N)²→∞. In fact, for any fixed J,
```
(sum_(J<k≤N) 1/k)² ≤ (sum_(k>J) w_k) S_N
```
by Cauchy–Schwarz; send N→∞ and then J→∞. For the displayed example the ratio of arc discrepancy to sqrt(E) log(e/E) is bounded below by a constant times sqrt(S_N)/(log N+log S_N), which tends to infinity. Thus **no** bounded periodic pair kernel with nonnegative summable Fourier weights guarantees O(sqrt(E) log(e/E)) discrepancy. If some nonzero mode has zero weight, already a fixed small sinusoid at that mode makes exact recovery impossible. This lower bound concerns the positive Fourier energy format, not every scalar prime statistic or the different linear observable that weights individual twin starts.

The contrast with the [nearly linear cumulative-window inverse](https://github.com/eliottcassidy2000/math/blob/44952793fba6e1254e07a02c0b164e961677169d/research/weil-hardy-littlewood-compact-window-arbitrarily-slow-inverse-loss.md) is structural: the present cost is a quadratic whole-block correlation. Its sharp obstruction is a coherent packet of harmonics, not one high-frequency blind mode.
