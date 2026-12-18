# Two noisy reference stars recover coordinates at the sharp ε/g scale

[Parmenides's robust order theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/7af2f80e7f35d3c3c2bb6ad3df91e6ecf9ee6159/concepts/rooted-cycle-observations/circle-pair-jet-adaptive-order-uniform-noise.md) recovers labeled circular order from normalized band-edge reads of f(d)=d(1−d), for additive error ε≤g²/121 and known minimum separation g. The same at-most 2n−3 reads recover **positions** in sup circular distance up to rotation/reflection, with error at most **6ε/g**. The worst-case scale ε/g cannot be improved, even with all reads and the order given. No distribution or independence of the errors is assumed.

## Recover positions without individually inverting near-antipodal reads

Use the same anchor 0 and a retained pivot at coordinate r, oriented so 0<r≤1/2. Complete its second star by also querying the deferred mark if there is one: that mark was not queried in the order pass, leaving a slot in the original 2n−3 bound. The order determines whether each x is on (0,r) or on (r,1), including a deferred mark near the anchor antipode. Let s be the inverse estimate of r from the clipped first-star read, and put τ=g/11. The order proof gives
```
|s−r|≤τ,     s≥10g/11,    r,s≤1/2−12g/55.
```
The sharper secant bound for this pivot is |s−r|(1−s−r)≤ε, exactly from the quadratic. If s≤1/4 then s(1−s−r)≥(10g/11)/4; if s≥1/4 then s(1−s−r)≥6g/55. Thus in both cases this product is at least 6g/55.

Subtract the two **raw** star readings for each mark, rather than subtract two separately inverted distances. The true difference is affine in x on each known arc (because f(x)=f(1−x)):
```
H_r(x) = f(d(0,x))−f(d(r,x))
       = (2x−r)(1−r)        when 0≤x≤r;
       = r(1+r−2x)          when r≤x≤1.
```
Solve the corresponding affine equation with r replaced by s and right hand side equal to the observed difference. This is an affine extension on the *true arc label*, so it remains valid even if a reconstructed coordinate just crosses the estimated pivot. On the first arc |H_s−H_r|=|s−r|(2x+1−r−s) and on the second it is |s−r|·|1+r+s−2x|. Both factors are at most 1+τ (use x≤r in the first and x≥r in the second). The new slope magnitude is at least 2s. The resulting coordinate error therefore satisfies
```
|x_est−x| ≤ ε/s + (1+τ) ε / [2s(1−s−r)] < 6 ε/g ,
```
using g≤1/4 because n≥4. Reduce the estimated positions modulo one. The pivot's own error also obeys the bound by its secant estimate. These formulas avoid the zero derivative at d=1/2 entirely in the final inversion. A deterministic 16,000-configurations replay of both affine branches with independently chosen endpoint perturbations (using the order furnished by the first pass) agreed with the bound.

## Matching scale obstruction with the order held fixed

For 0<g≤1/6, compare X=(0,g,1/2,1/2+g) with Y=(0,g,1/2+δ,1/2+g+δ), where δ=ε/(2g), 0<ε≤g²/121. Both are g-separated and have the same order. Only the cross-cluster reads change; their two quadratic arguments differ by δ near the antipode, so their change is at most 2gδ+δ²<2ε. Their midpoint transcript is allowed for both. The distance of labels 0 and 2 changes by δ, so X,Y cannot be aligned within less than δ/2 in sup positional distance under any isometry. The triangle inequality on rotation/reflection classes then makes any common estimate cost at least δ/4=ε/(8g) in one case. This is a position lower bound, independent of the four-label **order** swap obstruction in Parmenides's note.

The argument is a piecewise-linear conversion of the band-edge quadratic ruler once the marked arc is retained. It does not read the whole mass profile or assume the strict-gap parameter is known from this noise model.
