# The Shannon switch is parity versus blocks, not the hinge ladder

For the [mixed-lag one-bit Rule 30 model](rule30_mixed_timing_one_bit_convex_scores_split_20261211.md), let b be the weight of {0,1} noise and a=1−b. Write
```
φ(v)=[(1+v) ln(1+v)+(1−v) ln(1−v)]/2
```
with natural logarithms (divide by ln 2 for bits). A relaxed zero-imbalance continuous block has Shannon score φ(b); the actual N-phase block pays a factor 1−2/N. Parity has score φ(a). **No internal imbalance beats the larger relaxed endpoint**, uniformly with a strict deficit at least 0.02 x(1−x) nats. Consequently parity is exactly optimal for b≤1/2 at every size, and for each fixed b>1/2 the contiguous block is exactly optimal for sufficiently large N. Near b=1/2, for all sufficiently large N the finite optimum is exactly the maximum of the two actual endpoint scores. Its unique switch is
```
b_N = 1/2 + φ(1/2)/[φ'(1/2) N] + O(N^−2),
φ(a_N) = (1−2/N) φ(b_N).
```
The many internal optima for [hinge scores](rule30_equal_mixture_hinge_threshold_20261211.md) therefore do not carry over to Shannon near the switch. No claim is made for uniformly all b near 1 at small N.

## Bounding the continuous score

At positive imbalance x the best shape has score
```
I(x;b) = x φ(ax) + (1−x)[φ(b+ax)+φ(b−ax)]/2.
```
Here φ is even. Put B=φ(b), C=φ(a), E=[φ(1)+φ(b−a)]/2. Use the absolutely convergent positive series of φ in the even powers p≥2 with coefficients 1/[p(p−1)]. In degree 2 the moment is exactly a²x²+(1−x)b², so compared with the linear interpolation of endpoint moments it loses a²x(1−x). For each p≥4, the change in the center term from x a^p is nonpositive, and the symmetric endpoint increment
```
g_p(x) = [(b+ax)^p+(b−ax)^p]/2 − b^p
```
is convex on [0,1], vanishes at zero, and is bounded by x g_p(1). Sum the degrees, accounting for the degree-two term separately, to obtain
```
I(x;b) ≤ xC+(1−x)B + x(1−x)(E−B−a²).
```

To bound the coefficient with the endpoint gap, convexity of φ on [0,1] gives E≤max(a,b) ln 2. If b≤1/2, then
```
E−B−a²−|C−B| ≤ a ln 2 − a² − φ(a) ≤ −0.025.
```
The right-hand function is decreasing for a≥1/2 and its value there is below −0.025, using ln 2<0.7 and φ(1/2)>1/8. If b≥1/2 the corresponding upper bound is
```
g(b)=b ln 2 − (1−b)² + φ(1−b) − 2φ(b).
```
It has g(1/2)<−0.025, g'(1/2)=ln 2+1−3 atanh(1/2)<0.08, and g''≤−3 on [1/2,1), since φ''(u)=1/(1−u²) and b≥1−b. Its total possible rise is at most 0.08²/6, so this upper bound is less than −0.02 as well. In either case the distance from the interpolated endpoints to their maximum pays x(1−x)|C−B|. The stated strict deficit follows.

## From relaxed endpoints to the finite switch

Near x=0, I(0;b)=B and ∂I/∂x(0;b)=−B. This derivative is continuous uniformly for b in a fixed small closed neighborhood of 1/2 and x near zero. Choose an absolute strip where it is at most −3B/4. Every positive grid imbalance starts at x=4/N, so in the strip its score is at most B−3B/N, strictly below the actual block. At x=1, the one-sided derivative is C+aφ'(a)−E. It is strictly positive at b=1/2 (its value is about 0.0589); it is continuous nearby, including the one-sided limit at x=1, since the potentially singular derivative is multiplied by 1−x. Thus parity wins throughout an absolute strip near x=1 for b near 1/2. Any compact region between the strips loses by a fixed amount in the continuous bound, whereas the actual endpoint penalty is O(1/N). This proves that only the two endpoints contend at all sufficiently large N in that neighborhood. The equation for the switch has a unique root by monotonicity of the two endpoint scores, and Taylor expansion gives the formula.

For fixed b>1/2, the same derivative argument near zero works, and away from zero compactness and C<B give a fixed strict gap below B, including at x=1. For b≤1/2 parity does not pay an endpoint penalty, so the continuous bound already proves exact optimality.
