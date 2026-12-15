# Every positive rational concentration hides some Ferrers shape

Input: [terminal Ferrers compression](https://github.com/eliottcassidy2000/math/blob/e320ce15db2157fe4dcba31fb35e78bb59a018b3/research/reconnection-terminal-ferrers-polynomial-compression.md). If an occupancy shape is μ, its terminal likelihood, up to a common factor at fixed sample size and label count, is F_μ(x)=∏_(parts m of μ) (x)_m, where (x)_m=x(x+1)…(x+m−1). Nonzero differences have finitely many roots for a fixed pair and a fixed sample size. Across sample sizes, **every positive rational concentration is exceptional**, even with at most four occupied labels.

Let x=a/b with positive coprime a,b. Take equal-size shapes
```
μ = (a+b+2, a, 1, 1),       ν = (a+b+1, a+1, 2).
```
Cancel their common factors in the full products. The remaining ratio is
```
F_μ(x)/F_ν(x) = x(x+a+b+1)/[(x+a)(x+1)].
```
Thus equal likelihood is exactly bx=a, and the comparison reverses there. The witness uses t=2a+b+4 draws and is the seven-draw pair at a=b=1. By adding a common row of arbitrary positive length, persistent collisions occur at every larger t once five available labels are allowed. With q≥4 the original pair is already valid at t; unoccupied labels do not affect its likelihood comparison. The two shapes are incomparable by majorization. This proves density of exceptional positive concentrations as t grows without suggesting that the finite exceptional set at a fixed t is dense.

## Two unmatched factors give rational crossings; three suffice for irrational ones

If after cancelling common factors two factors remain on each side, the residual polynomials are monic quadratics with integer coefficients. A nonidentical difference is affine in x, so a crossing is necessarily rational; replacing one factor per side never crosses. The rational construction is therefore minimal in the number of unmatched factors for any crossing.

For three factors, take (m+2,1,1) versus (m,4) for m≥5. The unmatched products are x(x+m)(x+m+1) and (x+1)(x+2)(x+3), and their difference is
```
(2m−5)x²+(m²+m−11)x−6.
```
It has one positive crossing. At m=5 it is (√481−19)/10. For all m≥30 the discriminant lies strictly between (m²+m−11)² and (m²+m−10)², since 0<24(2m−5)<2(m²+m−11)+1. The positive roots are therefore irrational; the positive coefficients increase with m and the roots strictly decrease to zero. This yields infinitely many genuine quadratic exceptions, with at most three occupied labels.

A terminal concentration test is evaluation of the full Ferrers polynomial at one point. Keeping the polynomial keeps every comparison, but a single fixed point can retain the whole likelihood and still identify distinct shapes. This is an exact instance of evaluated data not specifying their universal carrier; it is not a claim about global shtuka descent.
