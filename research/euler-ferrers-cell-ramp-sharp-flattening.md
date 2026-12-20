# Sharp flattening law for the microscopic Ferrers ramp

Start from the [cell-scale interpolation](https://github.com/eliottcassidy2000/math/blob/8bad845fb472a35dba039946277323f636ea9909/research/gauss-ferrers-deep-jump-cell-scale-interpolation.md). Keep the continuity point, q0>0, ell=2/9, and the unit-circle probability rho=dQ/ell fixed. For the limiting cell kernel G_lambda, its flattening as lambda grows has a first-order shape. Define z=(u−x) mod 1, choosing z in (0,1] so the forward displacement is strictly positive. Put B_1(z)=z−1/2 and B_2(z)=z²−z+1/6; use the same period convention. Then for S=6lambda q0≥1, exactly
```
G_lambda(x) = 3ell q0²
  − ell q0/lambda ∫ B_1(z) rho(du)
  + ell/(12lambda²) ∫ [B_2(z)−B_2({S−z})] rho(du).
```
Thus lambda times the deviation from its mean converges uniformly to a fixed nonzero sawtooth convolution. The second term in the deviation remembers the fractional part of the ramp length S. This is a statement about the microscopic kernel itself: passing the sharp second-order term back to the original two-scale cells would need a correspondingly sharper freezing estimate.

Proof. The forward ramp for fixed u sums over offsets z+j, j≥0. If y=S−z≥0, direct summation gives
```
sum_(j≥0) (y−j)_+ = [y²+y+{y}(1−{y})]/2.
```
Multiply by ell/(6lambda²), integrate, and expand y=S−z. The second-order term is bounded uniformly by ell/(48lambda²), since the range of B_2 has width 1/4. The leading convolution is not zero: its first Fourier coefficient has absolute value |rho_hat(1)|/(2π)=5/(32π), by the first nonzero Fourier mode of the named jump measure. In particular the uniform flattening rate is genuinely of order 1/lambda, with a fixed profile even though the next correction oscillates. This names exactly what remains of the microscopic cell beyond its diffuse average.
