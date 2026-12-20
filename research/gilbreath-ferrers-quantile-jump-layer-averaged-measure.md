# Averaging the Cantor jump layer gives an explicit atomic measure

[Euler's clipped-quadratic jump layer](https://github.com/eliottcassidy2000/math/blob/3fe3525cfa7b377a67e633103be3e1ed82ea0be0/research/euler-ferrers-quantile-next-order-jump-layer.md) is not uniform in phase. Averaging across phases does not erase it: the next correction is an atomic Stieltjes measure with an exact cubic jump weight.

Use Euler's remainder R(s) after subtracting both the quadratic and integrated-quantile terms, Q the left-lobe Cantor quantile, and define
```
lambda_n=(3/8)^n,   F_n(v)=8^(2n) R(3^(-n) v).
```
For every continuous test phi of compact support in (1/3,1),
```
lim integral phi(v) [F_n(v)-Q(v)^2/16] dv / lambda_n
    = (1/64) integral phi(v) d(Q(v)^3).
```
In particular the weight of a jump from q_- to q_+ is (q_+^3-q_-^3)/64, not merely a multiple of the jump in Q or in Q squared. The limit is purely atomic. Indeed Q is monotone and its jumps are the Cantor complement gaps; their sum is the full hull length because the Cantor set has measure zero. The cube also has only jumps since it is Lipschitz on the quantile range and monotone.

## Proof by translating the positive part

Upon scaling y=8^(-n) w in the exact remainder, confinement restricts w to a common bounded interval. Replace a_n(v)=1/[2(1+2*3^(-n)v)] by 1/2, costing O(3^(-n)) uniformly; this is o(lambda_n). Apart from that error the integrand is 4 g_w(v+3 lambda_n w), where
```
g_w(v)=[Q(v)/8-w/2]_+.
```
At lambda=0 its w-integral is Q(v)^2/16. For any compactly supported continuous phi, shifting this monotone function gives in the weak limit
```
integral phi(v) [g_w(v+3 lambda w)-g_w(v)] dv / lambda
    -> 3w integral phi dg_w.
```
This follows by writing the difference as the Stieltjes integral over (v,v+3 lambda w] and taking the moving interval average of phi. All g_w have uniformly bounded variation and w stays bounded, so one may integrate the limits. Finally
```
12 integral_0^infty w [q/8-w/2]_+ dw = q^3/64.
```
The asserted measure follows. This argument handles all dense ternary jumps simultaneously without adding overlapping single-jump approximations.

## Exact full phase average, including the seam

For a uniform phase over [1/3,1], the unnormalized phase integral satisfies
```
integral_(1/3)^1 F_n(v) dv
 = (1/16) integral_(1/3)^1 Q(v)^2 dv
   + lambda_n [(7/9)^3-(7/72)^3]/64 + o(lambda_n).
```
To see the endpoint contribution, extend Q immediately above one by Q_ext(v)=8Q(v/3): this is the correct scale wrap of 8^n Q(3^(-n)v). The forward-translation integral over an interval uses right traces at both endpoints: its difference equals the integral gained just above the right endpoint minus the integral lost just above the left. The relevant values are Q_ext(1+) = 8Q(1/3+) = 7/9 and Q(1/3+) = 7/72. Thus omitting the wrap jump would give the wrong averaged coefficient. This remains a theorem about the synthetic budget quantile, not prime gaps.
