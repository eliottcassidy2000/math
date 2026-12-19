# The rough Li–Shen parity average still has a positive main term

[Euler's untrimmed obstruction](https://github.com/eliottcassidy2000/math/blob/0c15a7892503030be0a744aa03939e8390197fa7/research/binary-goldbach-li-shen-unsigned-weight-signed-target-fails.md) gives a log log gain from small-factor semiprimes. Trimming them at the cutoff N^(1/11) removes that divergence, but not the **positive main term**. The sufficient tiny signed bound for the original lower certificate is still false for this simple trimmed statistic. This is unconditional and does not challenge Li–Shen's 1+2 theorem.

For fixed 0<alpha<1/2 let
```
D_alpha(N) = sum_(p prime, m=N-p>=2, least prime factor(m)>=N^alpha)
                   m max(W_N(m),0) mu(m),
```
where W_N is [the integer score](https://arxiv.org/html/2612.02559v2#S2.SS1). Then summing over even N in [X,2X] gives
```
sum D_alpha(N) = (7/6) K(alpha) X³/log² X + o_alpha(X³/log² X),
K(alpha) = 2 log((1-alpha)/alpha) + 2 log(7/3) - 4       (alpha<=3/10),
         = 4 log((1-alpha)/alpha) - 4                   (alpha>=3/10).
```
In particular K(1/11)=2 log(70/3)−4≈2.29977. The unique parity-neutral cutoff for this weight is
```
alpha_* = 1/(1+3e²/7) ≈ 0.239996.
```
For the equal-weight positive prime-or-distinct-semiprime pool instead of W_N, the comparable coefficient is log((1−alpha)/alpha)−1, with neutral cutoff 1/(1+e)≈0.268941. The latter is independent of the Li–Shen score breakpoint.

## PNT calculation in a rectangle

Write p=Xu and m=Xv. First restrict to fixed positive distance from the axes u=0 and v=0, and work in rectangles contained in the band 1<=u+v<=2. The prime p contributes density X/log X in u. A prime complement contributes density X/log X in v, has Möbius sign minus and score four. The parity restriction on N is automatic for odd primes and odd semiprimes (p=2 has negligible total contribution).

For a squarefree semiprime complement write m=qr with q<r, and set t=log q/log X. On fixed exponent subintervals strictly inside (0,1/2), at fixed q the prime number theorem for r in the corresponding fixed-ratio interval gives density X/[q(1−t)log X] in v, uniformly in q. The reciprocal prime sum in exponent coordinate tends to dt/t, by partial summation of PNT. Thus the factor-marked density is
```
X/log X * dt/[t(1−t)] dv,   alpha<t<1/2.
```
The q near sqrt(X) end band can be bounded by O(epsilon X/log X) for t in [1/2−epsilon,1/2+O(1/log X)] using the elementary PNT upper bound for r and the prime reciprocal sum on that band. The same bounding argument applies around the two fixed exponent breakpoints, so replacing N^alpha by X^alpha and N^(3/10) by X^(3/10) does not change the limit. For each semiprime, the smaller factor is the unique factor mark. Since m is comparable to X, both factors cannot be at most N^(3/10), and the larger factor exceeds that threshold. Hence the score is two below the 3/10 split for the smaller factor, and four above. Möbius contributes plus. Integrating the weighted density in t and subtracting the prime coefficient four gives K.

Riemann sums now cover the band. For completeness, discarding p<epsilon X or m<epsilon X changes the sum by O_alpha(epsilon X³/log² X) in the limsup: the prime number theorem controls p, and for positive-score composite m<=epsilon X the upper bound over q>=X^alpha is O_alpha(epsilon X/log X) by the bound for prime r<=epsilon X/q and the bounded reciprocal sum of q between X^alpha and sqrt(2X). The same argument controls the large coordinate in the other axis strip. Finally the weight m contributes Xv, and
```
integral_(u,v>0, 1<=u+v<=2) v du dv = 7/6.
```

The same proof works with any fixed nonnegative bounded Riemann-integrable weight in (p/X,m/X) in a compact comparable-size region: replace the factor 7/6 by the corresponding integral, and the parity coefficient is unchanged. In particular a positive shape-only reweighting cannot make this average negative at a cutoff below the critical exponent. This statement does not cover extra factor-dependent switching terms or a pointwise estimate at or above the critical exponent. Negative mean above the cutoff does not imply a negative signed sum for every even N.
