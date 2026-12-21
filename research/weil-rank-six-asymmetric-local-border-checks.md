# Local seven-row elimination in the asymmetric rank-six search

The [leg-matching degree coloring](hadamard-tower-rank-six-three-leg-rigidity-and-five-anchors.md) excludes cyclic symmetry altogether for a passing corner, which dominates the separate [field-spread cyclic filter](weil-rank-six-cyclic-field-spread-kernel-escape.md). The useful remaining search is asymmetric.

On either bordered leg write f for its kernel partner and extend f(0)=0. For every linear subspace U of dimension r≥2, the restriction f|U has Boolean degree at least r−1: the border pairs x with f(x) to give the nonzero indicator on U, of degree r. The right hand side of any affine border system is therefore already impossible when a single three-dimensional parameter subspace has a linear matched chart.

An exact streaming check, not restricted to linear f|U, is to XOR the seven rows x⊗f(x) over nonzero x in U. If the XOR is zero, their right hand sides XOR to one, a seven-row negative certificate. In a 5-anchor search this can be run on 155 three-flats through zero as soon as the first five slices are filled, separately on each border. Once all six slices are filled the bank has 1,395 such three-flats. These counts are the binary Gaussian binomials [5 choose 3] and [6 choose 3]. A nonzero XOR for every tested flat is necessary, not sufficient: use full elimination on each border to certify any survivor.

A cheap equivalent test uses a basis u₁,u₂,u₃ of U. The three row coordinates of the XOR in that basis are
```
sum over (t₁,t₂,t₃) with tᵢ=1 of f(t₁u₁+t₂u₂+t₃u₃),  i=1,2,3.
```
Each sum is a four-vector XOR, so the local check need not construct any 36-column rows. In terms of the square-free Boolean expansion of f|U, these are respectively c₂₃+c₁₂₃, c₁₃+c₁₂₃, c₁₂+c₁₂₃. Thus it also rejects some nonlinear restrictions: it rejects exactly when the three quadratic coefficients and the cubic coefficient all agree. This is a particularly short obstruction to use alongside the five-anchor rank checks, not an existence claim.
