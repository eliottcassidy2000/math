# A hexagonal Fourier localizer improves the many-harmonic horizon bound

For the named spectrum {0,δ,…,kδ}, write T_k for the infimum of δ times the horizon of an exact positive correlated clock. The [missing-square argument](https://github.com/eliottcassidy2000/math/blob/46edad3862ece6050cd3df4f1f25692ff7927596/research/riemann-artin-many-harmonics-optimal-horizon-asymptotics.md) gives inverse-k saving and an upper asymptotic coefficient 8√2π for k(4π−T_k). Reading the [actual Fourier hexagon](https://github.com/eliottcassidy2000/math/blob/d721a2520faa5a69b63e912a3b060305683e49c7/research/riemann-artin-named-progression-optimal-atom-count-hexagonal-codes.md) instead of tensorizing the localizer improves this to
```
4π ≤ liminf k(4π−T_k) ≤ limsup k(4π−T_k) ≤ 16√2 .
```
The leading coefficient and whether the limit exists are still open.

## An exact finite Rayleigh test

The required moments vanish on the nonzero integral points of H_k, where H_k={ (a,b): max(|a|,|b|,|a−b|)≤k }. Put R=floor((k−1)/2). For any real lattice array q with support in H_R, normalize its square sum to one and set
```
E(q) = (1/2) Σ_n [(q(n+e₁)−q(n))²+(q(n+e₂)−q(n))²].
```
For k large enough that E(q)≤2 the exact bound is
```
4π−T_k ≤ 4 arccos(1−E(q)).
```
Indeed if T=4π−4α is a realized horizon, its residues avoid the square centered at c=2π−α in each coordinate with half-side α. Outside the square, cos(x−c)+cos(y−c)≤1+cos α. Multiply that inequality minus its right side by the square modulus of the Fourier polynomial with coefficients q, translated by (c,c). The input polynomial square has support in H_{2R}, and multiplying by either cosine grows the hex radius by at most one. Therefore exactness makes the clock average equal to the constant Fourier coefficient. The latter is 1−E(q)−cos α, by shifting the coefficient array by e₁ and e₂ and expanding the two difference squares. It must be nonpositive. The infimum follows by taking realized horizons approaching T_k. Independent root grids still supply the left coefficient 4π.

## A single ellipse gives a closed constant

Let M=[[1,1/2],[1/2,1]] and put f(z)=(1−zᵀM⁻¹z)_+, q(n) proportional to f(n/R). The ellipse zᵀM⁻¹z≤1 lies in H₁ since each defining normal e₁,e₂,e₁−e₂ has squared support radius dᵀMd=1. So this is an allowed coefficient array; no unavailable Fourier moment is being used.

By Riemann sums, R² E(q) tends to (1/2)∫|∇f|²/∫f². For the finite differences, the scaled increments converge uniformly away from the boundary ellipse, are uniformly bounded everywhere by the Lipschitz constant, and the boundary is negligible; hence the same Riemann argument applies. In coordinates z=M^(1/2)u, the disk integral of (1−|u|²)² is π/3 and the matrix integral of 4uuᵀ is πI. The Jacobian cancels. This gives limit (3/2)tr(M⁻¹)=4. As R/k→1/2, the arccos bound gives 16√2. Equivalently one can compute the exact rational finite Rayleigh energy from q(a,b) proportional to max(0,3R²−4(a²−ab+b²)); the arccos is the only transcendental evaluation. The finite Dirichlet eigenvector of the hexagonal lattice can only improve the test; it need not produce the exact clock constant.

## Three archive connections

- [Radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): the test is determined by a whole missing region, not one named frequency.
- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): the observed frequencies include a marked mixed seam, and the ellipse has to respect its third supporting normal rather than choosing the coordinate weights independently.
- [Positive-notch threshold stability](https://github.com/eliottcassidy2000/abstract-structures/blob/969b45ec0f5867b7bbe1d9f4eebbdc60fc8205a7/abstract-concepts/positive-notch-binomial-threshold-stability.md): a positive test sees a quadratic penalty near its zero set. Here the penalty is an explicit difference energy supplied by the geometry of the full measured support.

This is a horizon obstruction for a finite Fourier readout, not a statement about the arithmetic spectrum.
