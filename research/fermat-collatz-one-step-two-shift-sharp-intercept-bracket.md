# The single-step two-shift Collatz envelope cuts off between 1.595 and 1.596

This concerns the **scalar one-step domination test**, not the best intercept for Collatz or even for block certificates. [Hadamard](https://github.com/eliottcassidy2000/math/blob/c165a196d7546b674b2dde155dc29519f6ae7fe8/research/hadamard-collatz-exact-envelope-intercept-eight-fifths.md) gave 8/5 using both shifts, after [Euclid's inner-shift result](https://github.com/eliottcassidy2000/math/blob/e08e0099b1e210de5259b86d0000c248f13a722d/research/euclid-collatz-recentered-envelope-exponent-intercept-two.md). [Lagrange's eleven-step certificate](https://github.com/eliottcassidy2000/math/blob/6df20eb939fad32ebe76cba8f2b9840f7d265c3e/research/lagrange-collatz-eleven-step-envelope-height-five-fourths.md) already reaches 5/4 and is not subject to the obstruction below.

Let q=log(log(2)/log(3/2))/log(3), ρ=((1/2)^q+(3/2)^q)/2, W=max((1+1/λ)A,A+B/b), and kill at W≤1. Retain 0≤s<1 and the potential V(W)=(W−s)^q−a for W>1, 0 otherwise, with a<(1−s)^q. The scalar updates are W/2 and 3W/2+d, where d=1/(2b). These dominate the actual envelope updates. A one-step rate ρ is feasible at b=399/250=1.596 with s=6009/10000, a=7257/50000 (and hence at larger b). It is impossible for any s,a in this family when b≤319/200=1.595.

## Reduce the many heights to one maximum

Put u=W−s, E=(u−s)/2 and O=3u/2+s/2+d. For W>2 the exact condition is
```
F(u;s,b)= (E^q+O^q)/2 − ρu^q ≤ (1−ρ)a.
```
The sign of F'(u) is the sign of
```
J(1/u) = (1/2)^q[(1−s/u)^(q−1)−1]
        +(3/2)^q[(1+(s+2d)/(3u))^(q−1)−1].
```
J(t) is strictly convex on the high-zone domain and J(0)=0. Its sign can switch from negative to positive at most once as t increases. Thus a positive-to-negative bracket for F'(u) isolates the global maximum on the entire high zone.

For 1<W≤2 the even child is killed. The remaining condition for all W in that interval is a≤U(s,b), where
```
U(s,b)=[ρ(1−s)^q − (3/2+d−s)^q/2]/(ρ−1/2).
```
Indeed the numerator at general W is increasing: its derivative is at least q(ρ−(3/2)^q/2)(W−s)^(q−1)>0, since O≥3u/2. The endpoint W→1 is sharp. Monotonicity in b follows directly from the scalar odd update and monotonicity and positivity of V.

## Upper certificate: b=1.596

For the stated s, independently enclosing the endpoints at l=5.130, h=5.132 gives
```
     9e−8 < F'(l) < 1e−7
    −2.1e−7 < F'(h) < −2e−7
     F(l)+(h−l)q[E(l)^(q−1)/4+3O(l)^(q−1)/4−ρh^(q−1)] < 0.00494658
     (1−ρ)a > 0.00494832
     U(s,b) > 0.14519248 > a.
```
The expression on the third line bounds F throughout the bracket by monotonicity of the individual powers with exponent q−1. Strict convexity of J settles everything outside it. The minimum positive surviving V is (1−s)^q−a. Iteration bounds surviving mass by V(1+1/λ)ρ^t/[(1−s)^q−a]. As in the [matching coefficient-word lower bound](https://github.com/eliottcassidy2000/math/blob/b56daae3c8d6dee459ed57069c632d622a7511f8/research/collatz-joint-envelope-shifted-potential-exact-decay-exponent.md), rotating words with ceil(t log_3 2) odd steps gives at least binom(t,ceil(t log_3 2))/t surviving words, so the exponent is exact. This is a word-mass statement, not elimination of all positive integer trajectories.

## Family obstruction: b=1.595

Keep one fixed high-zone test u₀=5.13 and combine it with the low endpoint. Necessarily G(s)=U(s,b)−F(u₀;s,b)/(1−ρ)≥0. Write k=1−q. Differentiating gives the uniform bounds
```
−U''(s) ≥ qk[ρ−(3/2+d)^(q−2)/2]/(ρ−1/2) > 0.4089,
−F_ss(u₀;s,b)/(1−ρ) ≤ qk{[(u₀−1)/2]^(q−2)+(3u₀/2+d)^(q−2)}/[8(1−ρ)] < 0.3455.
```
For the first use (3/2+d−s)/(1−s)≥3/2+d and (1−s)^(q−2)≥1. The second uses 0≤s<1 to bound the bases separately. Thus G is strictly concave, with G(0.6009)<−0.00046271 and |G'(0.6009)|<0.00019414. The tangent is negative on [0,1], excluding every offset in this one-step family. At smaller b the odd branch can only increase.

For exact numerical enclosures above: interval arithmetic with outward rounding on the 10^−30 grid suffices. For log x, invert x<1; then set z=(x−1)/(x+1), sum 2Σ_(j=0)^159 z^(2j+1)/(2j+1), and bound the tail by 2z^321/[321(1−z²)]. All z used are ≤9/10. For exp y, sum orders 0 through 80, with remainder at most e^4·4^81/81!<10^−30 as all |y|≤4. No numerical search over the continuum is needed. The 11-step 5/4 proof shows why this is a limitation of the chosen certificate rather than a lower bound for the problem.
