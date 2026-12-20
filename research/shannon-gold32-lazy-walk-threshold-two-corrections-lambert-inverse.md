# Lazy-walk activity ladder: second correction and asymptotically exact inverse

This refines [Cauchy's threshold ladder](https://github.com/eliottcassidy2000/math/blob/937d3356a1c2637def38f17e708281b32369e345/research/cauchy-gold32-lazy-walk-return-threshold-ladder.md). For odd n, let q_n be the unique bias at which the n-step and (n+1)-step return probabilities of the lazy symmetric walk agree. Set L=log(4n), z_n=2n(1−q_n). Then

```
z_n = L + (1−L−L²/2)/n
        + (L³/6+9L²/8−L/8−21/16)/n²
        + O(L⁴/n³).
```

In particular the usual log(4n) approximation is eventually strictly high, with a signed correction of order (log n)^2/n. In the other direction there is a continuous threshold N(r), where r=2q−1→1 from below. Put λ=−log r, and
```
N0 = −W_{−1}(−λ/[2 sqrt(r)(1+r)])/λ.
```
Then
```
N(r)=N0+1/(λ N0−1)+O(λ/log(1/λ)).
```
Thus this explicit inverse pins the last odd distance of failed concavity up to a vanishing additive error, not just relative order. No claim is made at a threshold lying within that error of an odd integer. The application is to an abstract three-gate comparison model.

## Endpoint expansion

With r=2q−1 the equality for odd n is I_+(n,r)=I_−(n,r), where
```
I_+ = ∫_0^1 x^n sqrt((1−x)/(r+x)) dx,
I_− = ∫_0^r x^n sqrt((1+x)/(r−x)) dx.
```
Put y=1−x for the first integral, x=r(1−y) for the second. Expand the smooth factors at y=0, leaving the beta integrals exact. Uniformly on 1/2≤r≤1, the third derivatives are uniformly bounded on y∈[0,1], so the remainder is O(B(n+1,a+3)), relative O(n^−3). Thus
```
I_+ = B(n+1,3/2)/sqrt(1+r)
  × [1 + (3/2)/(2(1+r)(n+5/2))
       + 3(3/2)(5/2)/(8(1+r)^2(n+5/2)(n+7/2)) + O(n^−3)],
I_− = r^(n+1/2) sqrt(1+r) B(n+1,1/2)
  × [1 − r(1/2)/(2(1+r)(n+3/2))
       − r²(1/2)(3/2)/(8(1+r)^2(n+3/2)(n+5/2)) + O(n^−3)].
```
The log beta expansion is
```
log B(n+1,a)=log Γ(a)−a log n−a(a+1)/(2n)
      + a(a+1)(2a+1)/(12n²)+O(n^−3).
```
Taking logarithms and subtracting the two formulas gives
```
n log r = −log(2n sqrt(r)(1+r)) + A(r)/n + B(r)/n² + O(n^−3),
A(r)=−3/2+(3+r)/(4(1+r)),  B(1)=5/16.
```
Here B is a smooth bounded rational function on the indicated interval. To check its boundary value: the log coefficients at order n^−2 from the positive and negative beta/factor products are 19/32 and 9/32 respectively. Also A(1)=−1, A'(1)=−1/8.

By Cauchy's leading result z=n(1−r)=L+o(1). Expand the last equation with r=1−z/n:
```
−z−z²/(2n)−z³/(3n²)
= −L+(z−1)/n+(3z²/8+z/8+5/16)/n²+O(L⁴/n³).
```
Substituting z=L+a/n+b/n² and equating powers yields a=1−L−L²/2 and b=L³/6+9L²/8−L/8−21/16. For rigorous control, the derivative of the difference with respect to z is −1+O(L/n), so the displayed residual bounds the root error by O(L⁴/n³).

## Continuous inverse

For real n≥0 retain the same endpoint difference rather than the discrete return interpretation. After folding onto [0,1], its density has negative sign on (0,r) and positive sign on (r,1). Dividing the integral by r^n gives a strictly increasing function of n: the derivative multiplies each density by log(x/r), making both pieces positive. For r near 1 the continuous root exists near the large positive solution below.

Rewrite the endpoint equation as
```
f(n)=nλ−log(2n sqrt(r)(1+r)) = −A(r)/n+O(n^−2).
```
The large solution f(N0)=0 is the displayed Lambert W branch. Since N0λ~log(1/λ), f'(N0)=λ−1/N0>0. Evaluating at N0±C/(N0λ) brackets the root for a fixed sufficiently large C, and the monotonic folded integral ensures uniqueness. Taylor expansion there gives
```
N−N0=−A(r)/(N0λ−1)+O(1/(N0² λ)).
```
Use A(r)=−1+O(λ) to obtain the claimed inverse. For any fixed q close enough to one, all odd n<N(r) have the negative return difference and all odd n>N(r) the positive difference, with equality only at the threshold. This is the practical application of the sharper inverse to pair-distance balancing.

As a numerical sanity check (not part of the proof), at n=101 the exact scaled threshold is 5.7806859374, the leading log estimate is 6.0014148780, the first correction gives 5.7735940349, and the second gives 5.7808954662. At n=1001 the second-corrected value is 8.2535616755 versus 8.2535610561.

Archive inspiration: [MRB deterministic edge vs rare near-edge samples](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/05-knowledge/results/mrb_zero_edge_log_cubed_rarity_20261210.md) separates limiting support from a finite window; [the Pell marked cross term](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/research/collatz-pell-quadratic-tensor-scalar-alias.md) retains one more coordinate; [the lemniscatic hypergeometric moment audit](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/05-knowledge/results/sk_S4_lemniscatic_lambert_thm3012.out) motivates retaining exact beta moments rather than only their leading integrals.
