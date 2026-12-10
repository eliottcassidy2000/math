# Square-class exclusion one quarter-power above the Pollock shell edge

Fix a positive integer s and a positive integer m. Consider
positive integer legs of product m³, and in the layer
`a+b+c=3m+s` write `K=a²+b²+c²−3m²`. The real edge
curve for this layer in the divisor decoder is
```
n_* = 2(√(s²+3sm)−s)/3,
K_*(m,s) = 4ms+s²−2sn_*/3.
```
Near the lower edge, use the positive remainder h and integer
quotient k below, excluding the known zero-remainder family.
Then for every fixed s there is a constant c_s>0 such that
any competitor with `K−K_*<c_s m^(1/4)` must have
**nonsquare k**. This gives an effective quarter-power
exclusion for every square quotient, including growing k;
it is not a quarter-power gap for all competitors.

## 1. The exact quartic obstruction

Use the [edge divisor decoder](cauchy_pollock_exact_integral_norm_shell_bound_20261210.md).
Near the lower edge there is one negative deviation −n
and two positive deviations u,v with sum n+s.
Put `d=n³/(m−n)`, `z=u−v`, and `h=4sn−3d`. The
decoder gives
```
K−K_*=(2/3)(s(n_*−n)+h),
z²=4sn³/d−3n²+6sn+s²−4d.
```
We can restrict to `|K−K_*|≤m^(1/4)), since this is the range
of interest. In this range each of the three deviations
is O_s(√m) by the norm identity; their product has negative
size Θ_s(m^(3/2)) by `K=4ms+s²+2(-n)uv/m` (or by
the same identity before choosing the negative deviation).
Thus each deviation has magnitude Θ_s(√m),
and there is exactly one negative deviation because the
sum is positive. In particular `n,d≍_s√m`. If h<0, the
formula `z²=n²h/d+6sn+s²−4d` bounds `|h|=O_s(1)).
But d divides n³ and h≡4sn mod d, so `d | h³`.
A bounded nonzero h is impossible as d grows. Hence h≥0
throughout this near-edge range for large m. The h=0 case
is the known equality family.

For h>0 set `k=h³/d`, a positive integer. Then
`n=h(3h²+k)/(4sk)), and substitution gives the quartic
test
```
16s²k z² = (3h²+k)² + 8s²h³ + 24s² k h + 16s⁴k = F(h,k).
```
This also gives the necessary residue constraint
`k≡h² mod 4`. For even h the right side is k² mod 16
after imposing `h²≡0 mod 4` in the square (equivalently
it is a square congruent to (k+3h²)² with all other terms
zero). For odd h and even s the mod-16 condition is
`(k+3h²)²≡0` and hence k≡1 mod 4. For odd h and odd s
the right side is `(k−1)² mod 16` by direct expansion,
which gives the same conclusion.

## 2. A rational square-root gap uniform in square k

Start the Laurent square root of F with the rational
quadratic
```
R=3h²+(4s²/3)h+k−8s⁴/27.
```
Direct multiplication gives the **exact** remainder
```
F−R² = [(64/3)s² k+(64/81)s⁶]h
           +(16+16/27)s⁴ k−64s⁸/729.
```
In particular for `h≥1000 s⁶(k+1)` the remainder is
positive, R≥2h², and
```
0 < √F−R = (F−R²)/(√F+R) < 1/27.
```
For the upper bound use `√F+R≥4h²` and an upper numerator
of `(22s²k+s⁶)h+17s⁴k`; the displayed threshold is
more than sufficient. Because `27R∈Z`, there is no
integer strictly between R and R+1/27. But if k is a
perfect square, `√F=4s√k |z|` must be an integer.
Thus any square k on a genuine competitor satisfies
`h<1000s⁶(k+1)≤2000s⁶k`. This argument includes the
singular quartic k=s⁴ and does not require an
integral-point finiteness theorem.

Finally h≥0 gives `d≤4sn/3`, so the equation
`m=n+n³/d` implies n≤n_*. It follows that
`K−K_*≥2h/3`. Combining the preceding inequalities
with `k=h³/d` gives `h²>d/(2000s⁶)`, hence
`K−K_*≫_s m^(1/4)` in the square-quotient branch.
In particular the square class of d cannot equal the
square class of h for any genuine competitor closer
than that. The nonsquare quotient branch remains outside
this elementary exclusion.
