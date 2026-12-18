# The missing triangle improves the long-progression horizon constant

Let T_k be the optimal dimensionless horizon for exact cubic cancellation on {0,1,…,k}. The [hexagonal Fourier localizer](https://github.com/eliottcassidy2000/math/blob/c15ce7fa0403a0fb1272f7fdc725b1af898aa53b/research/weil-artin-hexagonal-localizer-horizon-constant.md) bounds limsup k(4π−T_k) by 16√2, using a missing square and two shifts. Keeping the entire missing triangle and tagging its hypotenuse with a third shift improves this to **12√2 ≈ 16.97**. The lower coefficient 4π from the independent grid still holds. No exact leading constant is claimed.

## Fit the metric to all three missing edges

A clock at T=4π−g projects to the torus without touching the open triangle x<2π, y<2π, x+y>4π−g in the lifted fundamental square. Take its barycenter (c,c), c=2π−g/3. With θ=(x−c,y−c) using local torus coordinates, consider
```
P(θ)=cos θ₁+cos θ₂+cos(θ₁+θ₂),
C=[[2,1],[1,2]].
```
Near zero, 3−P(θ)=(1/2)θᵀCθ+O(||θ||⁴). The three edge normals e₁,e₂,e₁+e₂ have the same dual squared norm 2/3 under C⁻¹. Their offsets from the barycenter are g/3; therefore the ellipse θᵀCθ<g²/6 fits inside the missing triangle. The relative shape is crucial: a Euclidean square only uses two of the three available normals.

Uniformly outside that ellipse on the torus, 3−P≥(1−o(1))g²/12 as g→0. To see uniformity, in a shrinking neighborhood of size sqrt(g) the Taylor remainder is a relative O(g) against the positive quadratic form. Outside the neighborhood the deficiency is ≳g by the same local quadratic bound and compactness, since zero is the unique maximum of P on the torus.

## Use the matching ellipse in Fourier space

Write M=C/2 and R=floor((k−2)/2). The coefficient array q(a,b) is proportional to f((a,b)/R), where f(z)=(1−zᵀM⁻¹z)_+, and normalize the square sum to one. Its support lies in H_R={max(|a|,|b|,|a−b|)≤R}: each of the three frequency normals has squared support radius one for M. Multiply the inequality for 3−P by the modulus square of the corresponding Fourier polynomial translated by (c,c). These squared weights have Fourier support in H_(2R), and each of the three tested shifts lies in H_1 (in particular e₁+e₂ is in H_1). Thus every nonconstant coefficient of the weighted inequality is an actually measured moment and vanishes.

The constant Fourier coefficient of (3−P) times the squared weight is
```
E_R = (1/2) Σ_n Σ_(a=e₁,e₂,e₁+e₂) [q(n+a)−q(n)]².
```
The constant coefficient of the squared weight alone is one. Hence E_R≥(1−o(1))g²/12. As in the two-shift proof, finite differences give R²E_R → (1/2)∫(∇f)ᵀC(∇f)/∫f². Transform to z=M^(1/2)u. Since C=2M, the radial profile gives exactly ∫|∇(1−|u|²)|²/∫(1−|u|²)²=2π/(π/3)=6. With R/k→1/2 this proves limsup kg≤sqrt(12·24)=12√2. The earlier [inverse-length bound](riemann-artin-many-harmonics-optimal-horizon-asymptotics.md) already ensures g→0 for near-minimizers. The same argument gives the bound on the infimal horizon by taking realized horizons arbitrarily close to T_k.

This is an exact use of the three-region geometry rather than an identification of numerical constants. The [marked-halves atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) motivates preserving the mixed edge x+y; the [hexagonal atom count](riemann-artin-named-progression-optimal-atom-count-hexagonal-codes.md) supplies the admissible frequency shape. The two ellipses are paired by the same matrix C. A better radial Dirichlet trial function can slightly improve the displayed constant, but need not give the exact horizon.
