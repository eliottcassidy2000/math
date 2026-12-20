# Second weak layer at the Ferrers quantile threshold

After [the atomic cubic correction](https://github.com/eliottcassidy2000/math/blob/e55f012fdc63f6c18284d3152941b165e17d1d48/research/gilbreath-ferrers-quantile-jump-layer-averaged-measure.md), there is a smooth-scale correction before the next jump term. For a smooth compactly supported phase test φ in (1/3,1), write δ=3^(-n), λ=(3/8)^n, and F_n(v)=8^(2n)R(δv) as before. Then
```
∫ φ F_n =
  (1/16)∫ φ Q²
  + (λ/64)∫ φ d(Q³)
  + (δ/8)∫ v φ Q²
  + (3λ²/1024)∫ φ'' Q⁴
  + o(λ²).
```
In particular the third term cannot be absorbed into the second-order jump error: λ²=o(δ), whereas δ=o(λ). The λ² term is a derivative of the quartic jump measure, not another positive atomic measure.

Proof. Confinement makes all w integrals range over one fixed bounded interval. For slope exactly 1/2, write g_w(v)=[Q(v)/8−w/2]_+. Shifting v to v+3λw translates the test function to φ(v−3λw). Taylor-expand the smooth test through second order, with a uniform o(λ²) remainder. The constant and first terms are the known quadratic and cubic terms. The second is 18λ²∫φ''(v)∫ w²g_w(v)dw dv; the inner integral is Q(v)^4/6144, by integrating up to Q(v)/4.

For the varying slope a_n(v)=1/[2(1+2δv)], separate its contribution by interpolating the slope from a_n(v) to 1/2. Inside that interpolation the difference between using Q(v+3λw) and Q(v) is bounded in L1 by O(δλ). Indeed the slope derivative at fixed w is −w times the indicator that the bracket is positive. All intermediate slopes are positive and decreasing in v. Thus if the two indicators differ, the unshifted indicator has not yet switched on but must do so by v+3λw. Each indicator is monotone in v, so the measure of this region is at most 3λw, uniformly in the interpolation parameter. The unshifted correction is exactly Q²/(32a_n)−Q²/16=δvQ²/8 upon integrating the triangles with the factor four. Finally δλ=o(λ²). Compact support keeps the calculation away from the wrap seam. This is a synthetic transport expansion.
