# A full-hexagon polynomial lowers the long-progression constant

For exact cubic cancellation on {0,1,…,k}, let T_k be the optimal normalized horizon. The [three-direction localizer](https://github.com/eliottcassidy2000/math/blob/7e6ee0b0d3b3925722042ea29f73492fcc49f209/research/riemann-artin-missing-triangle-three-direction-localizer.md) and [mixed hexagon refinement](https://github.com/eliottcassidy2000/math/blob/0e00e6ab590ad58ab5dcd6ff4405ecfd21be7e52/research/littlewood-artin-mixed-hexagon-inscribed-triangle-constant.md) keep all three physical sides of the missing triangle. Using a polynomial that vanishes on **all six Fourier boundary edges** rather than cutting off on the inscribed ellipse gives
```
limsup k(4π−T_k) ≤ sqrt(48·1386950183/257588147) < 16.077 .
```
The independent lower coefficient remains 4π. This is a strict improvement in a certificate, not an exact value of the clock optimum.

## Rational energy certificate

On H₁={max(|x|,|y|,|x−y|)≤1}, use
```
f=(1−x²)(1−y²)(1−(x−y)²)[100+40(x²−xy+y²)],
```
and extend by zero. The extension is Lipschitz. If q(n) is proportional to f(n/R), then its normalized three-direction difference energy satisfies
```
R² E_R → ∫_{H₁}(f_x²+f_x f_y+f_y²) / ∫_{H₁}f² .
```
This uses shifts e₁,e₂,e₁+e₂: their outer products sum to [[2,1],[1,2]], and the factor 1/2 in the difference energy gives the displayed density. Finite differences on compact subsets away from the six edges converge uniformly; the Lipschitz bound and vanishing boundary measure justify the Riemann sums.

Both integrands are invariant under (x,y)→(y,x), sign reversal, and (x,y)→(x,x−y). These permute the three forms x,y,x−y up to signs, and preserve both the polynomial and energy form (the gradient transforms by inverse transpose). The six triangular sectors therefore have equal integral. On one sector D={0≤y≤x≤1}, integrate every monomial by ∫_D x^i y^j=1/[(j+1)(i+j+2)]. Exact coefficient expansion gives
```
∫_D (f_x²+f_x f_y+f_y²) = 1386950183 / 189189,
∫_D f²                   = 257588147 / 189189.
```
As a check, dropping the last bracket entirely gives quotient (24641/37800)/(3167/26460)≈5.44638. With the bracket the quotient is ≈5.38437. No claim of an optimal polynomial weight is needed.

Take R=floor((k−2)/2). The weighted three-cosine certificate has support in H_k, and the phase-side deficiency is at least (1−o(1))(4π−T_k)²/12 by the cited triangular argument. Thus limsup k(4π−T_k)≤sqrt(48 lim R² E_R), giving the result.

## Archive transfers

- [Triangular hole and measured hexagon](https://github.com/eliottcassidy2000/abstract-structures/blob/04bcfa77a6d060b7685a11944b09a4da77deaa13/abstract-concepts/triangular-phase-hole-and-hexagonal-frequency-bank.md): the physical separator and the dual weights are independent choices.
- [Missing-square energy](https://github.com/eliottcassidy2000/abstract-structures/blob/a2b0419d018b293d649c8b0cf235e5eea2e3bac1/abstract-concepts/hexagonal-phase-clock-missing-square-energy.md): the full hexagonal Dirichlet shape is available and no longer needs an elliptical cutoff.
- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): the mixed step is e₁+e₂, not e₁−e₂; this fixes the sign of the mixed gradient and which hexagonal symmetry preserves it.

No arithmetic divisor or global descent theorem is implied.
