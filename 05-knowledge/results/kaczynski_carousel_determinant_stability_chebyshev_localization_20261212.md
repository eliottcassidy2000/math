# Chebyshev localization improves the carousel determinant stability exponent

2026-12-12. Use the [exact carousel moment comparison](hadamard_carousel_hamilton_determinant_exact_20261212.md), [Hadamard's first determinant rigidity bound](hadamard_carousel_determinant_deficit_stability_20261212.md), and the [norm-to-L¹ rigidity](kaczynski_carousel_norm_stability_and_even_matching_extremizer_20261212.md). A polynomial using several moment gaps at once improves the full-bias exponent from 0.35435… to **0.38050048…**, with no logarithmic loss. It does not close the gap to the short-arc example's upper limit of 1/2.

Fix 0<|t|≤1, let a=4/π² and u₀=a/9 (the first two squared carousel singular values), and put
```
      r₀ = arcosh(2 a²/u₀²−1) = arcosh(161),
      s₀ = arcosh(2 t^(−4)/u₀²+1).
```
If E=log R_car(t)−log R_K(t), then for balanced K the L¹ distance to a uniform carousel pullback is O_t(E^(r₀/(2s₀))). At t=1 the exponent is 0.3805004823….

## Locate the top spectral value using only odd-moment gaps

Write x_i for squared singular values, one per rotation plane, in decreasing order. Let a−d=x_1. The carousel values are a/(2j−1)², and Σx_i≤1/2. Put D_m=Σ (a/(2j−1)²)^m−Σ x_i^m. All D_m≥0, and E=Σ_(m odd) (2t^(2m)/m)D_m. In particular
```
       D_m ≤ (m/(2|t|^(2m))) E      for odd m.
```
If E→0 then d→0: whenever d≥d₀>0, a sufficiently high fixed odd moment has Σx_i^m≤(1/2)(a−d₀)^(m−1)<a^m, giving a fixed positive determinant gap. Thus assume d is small and nonzero.

A separate moment bound gives a sharp tail location. Take p=floor((1/2)log₉(a/d)). Then
```
       Σ_(i≥2) x_i^p ≤ C u₀^p + p d a^(p−1) ≤ C' u₀^p.
```
The first inequality follows by subtracting (a−d)^p from the carousel moment bound and using the bounded sum of normalized carousel tail powers. For the second, p(d/a)9^p stays bounded. Hence the whole nonleading spectrum lies in [0,u] with u=u₀ exp(O(1/log(1/d))), and we can choose u≥u₀.

## Localize with an odd Chebyshev test

Let T_L be the first-kind Chebyshev polynomial and use
```
        P_L(x)=x [ T_L(2x²/u²−1) / T_L(2a²/u²−1) ]² .
```
It has only odd powers and is nonnegative on nonnegative inputs. On [0,u] it is at most C x exp(−2L r), with r=arcosh(2a²/u²−1). Its value at a is a. For d small and L comparable to log(1/d), the derivative is ≥c L throughout [a−d,a]: write T_L(cosh v)=cosh(Lv), note v' is bounded below there, and the change in v across the interval is O(d). The cosh normalization therefore stays bounded away from zero there. It follows that
```
       Σ P_L(carousel) − Σ P_L(x_i) ≥ c L d − C exp(−2Lr).
```
Take L=ceil(log(1/d)/(2r₀)). Since r=r₀+O(1/log(1/d)), the last term is O(d), and this gap is at least c' L d.

The same gap is a signed linear combination of the controlled odd moments. The coefficients by successive powers of x² alternate in sign, because all roots of the squared polynomial in x² are positive. Thus the sum of absolute coefficients of P_L, weighted by |t|^(−2m) on power x^m, is exactly
```
     |t|^(−2) [ T_L(2|t|^(−4)/u²+1) / T_L(2a²/u²−1) ]²
     ≤ C_t exp(2L(s−r)),
     s=arcosh(2|t|^(−4)/u²+1).
```
Equivalently, evaluate the alternating coefficient series on x²=−|t|^(−4). The m factor in the individual moment-gap bound is at most 4L+1, so the gap above is at most C_t L E exp(2L(s−r)). Cancel L to get E≥c_t d exp(−2L(s−r)). Since s=s₀+O_t(1/log(1/d)) and r has the same precision, this is E≥c_t d^(s₀/r₀), without a logarithmic factor. Finally the norm deficit is comparable to d, and the prior L¹ stability takes a square root.

The improvement is not from increasing the highest power alone: the alternating Chebyshev coefficients keep the entire nonleading interval small while still responding linearly to the lost top eigenvalue. Positivity of the original moment gaps is essential to control the resulting signed combination.
