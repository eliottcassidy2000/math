# Paired compact twin windows tolerate erased log intervals at linear cost

[Two directed tapers](https://github.com/eliottcassidy2000/math/blob/c20843dd8383137aac3d04852fab5b181c1d8f1a/research/hardy-littlewood-two-directed-tapers-local-square-root.md) cancel their far endpoint. The [single integrated twin count](https://github.com/eliottcassidy2000/math/blob/ef07578a098bfca71f68c9216e4ccfff38e97e61/research/hardy-littlewood-triangle-deficit-averaged-and-erased-riesz-window.md) tolerates erased intervals. Here the same erasure rate holds for the **paired compact** test, with no initial-boundary term and no discounted past or future tail. The two missing sets need not agree, or be specified as input.

Write (f(t)=A(e^t)/V(e^t)-1) for a nonnegative nondecreasing count normalized by the twin prediction. Fix (H>0), let `r=exp(−H)`, and use these two reads on the same interval:
```
P(u)=∫₀ᴴ exp(−z) f(u+z) dz
Q(u)=∫₀ᴴ exp(z−H) f(u+z) dz.
```
Suppose |P| and |Q| are each at most ε on [t−1,t+H+2] except on sets whose **union** has length at most η. Then for large t and small ε,η,
```
|f(t)| ≪_H √ε+η.
```
The corresponding normalized triangle deficit is O_H(ε+η²+V(e^t)^−2). In particular it is enough that both compact errors tend to zero locally in measure as the log scale goes to infinity. There is no requirement to bound the reports on the exceptional sets a priori. Measuring mean absolute or mean square error is also sufficient by Chebyshev. Actual twin-prime cancellation still has to be proved.

## Why bad reports do not cost a square root in their length

The endpoint equations hold distributionally and almost everywhere:
```
P − P′ = f(u) − r f(u+H)
Q + Q′ = f(u+H) − r f(u)
(1−r²)f = P − rQ − (P+rQ)′.
```
First produce a bound on the unknown *count* using the positivity in the window. Choose a good start (u_*) in [t+H+1,t+H+2]. For any (x) in [t−1,t+H+1] and any (v) in [u_*,u_*+H], monotonicity and the bounded log derivative of (V(e^s)) give (f(v)+1\ge c_H(f(x)+1)). The good bound on (P(u_*)+1-r) therefore gives a uniform bound on (f(x)+1) throughout this region. The endpoint equations now make both reports uniformly Lipschitz on [t−1,t+1]. In its middle half, every point is within 2η of a good point, so on the entire erased set there the reports are O_H(ε+η). **Integrated** over the erased set, the extra uncertainty is thus O_H(η²), not O_H(η).

Take a short forward interval with both endpoints good, one in [t,t+δ/4], the other in [t+3δ/4,t+δ]. Take the reflected backward interval as well. For δ>4η such endpoints exist. On either interval the integrated equation gives the mean of f as O_H(ε+(ε+η²)/δ): its endpoint term costs O_H(ε), and its integral term costs O_H(εδ+η²). Monotonicity bounds the point value by these two one-sided means up to O_H(δ), by the bounded logarithmic derivative of V. Optimize at δ comparable to √ε+η. Limits cover ε=η=0.

## Sharpness even with both orientations

Choose a smooth bump ψ supported on (−1,1) with ψ″(0) nonzero. Set
```
g(u)=c a³ ψ((u−t)/a),  f=(D²−1)g.
```
Then f(t) is order a, and f and its derivative are respectively O(a) and O(c). For sufficiently small fixed c the model (V(e^u)(1+f(u))) is nondecreasing and has X-derivative between 0 and 1 at large X=e^u. Both taper reports vanish whenever the window entirely misses or entirely contains the bump: their two exponential moments are zero by integration by parts. Nonzero reads can occur only in two intervals of total length 4a around start points t and t−H, where their amplitude is O(a²). Taking η=0 gives the square-root obstruction, and taking η=4a with zero clean error gives the linear erasure obstruction. Flooring at each integer X changes relative count and local reports by O_H(1/V(e^t)), negligible for arbitrarily late centers. Thus sharpness also holds for unit-increment counts, up to arbitrarily small clean error.

This proof is finite in its log support. Compare [irregular sampling of one compact taper](https://github.com/eliottcassidy2000/math/blob/a5f95c595d99fac2ae1dfb14f70e543536210845/research/hardy-twin-compact-window-irregular-sampling-sharp-recovery.md) and [the sharp averaged inverse for a single taper](https://github.com/eliottcassidy2000/abstract-structures/blob/a526f1b0306289c106b22104050e1728c01eea45/abstract-concepts/hardy-littlewood-compact-window-sharp-mean-power-inverse.md): the two directions replace an infinite recurrence with a fixed local buffer, while the bad-set term uses positivity and Lipschitz control rather than interpolation of the prime count.
