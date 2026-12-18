# The second correction to central repunit mixing

With exactly L ones in a binary word of length 2L, reduce its value modulo q=2^L−1, and call the law μ. The first-order [three-state collision argument](https://github.com/eliottcassidy2000/math/blob/d3db70c60904a2ccc24fb3f164358ad67b34bd77/research/hardy-mersenne-two-balanced-blocks-total-variation.md) and [sharp leading coefficient](https://github.com/eliottcassidy2000/math/blob/2b722d70d9a3d43d6111c8c88ac4360243a477ac/research/riemann-mersenne-balanced-two-block-sharp-collision-constant.md) give χ²(μ||uniform)∼1/(12L). The next term is comparatively large:
```
χ²(μ||uniform) = 1/(12L) + 139/(96L²) + O(L^(-3)).
```
This is an unweighted integer comparison. It coexists with [growing pointwise multiplicity gaps](https://github.com/eliottcassidy2000/math/blob/f268e3efcc866ecbf454353a1e9fa070a11e6da0/research/riemann-repunit-two-block-central-mass-run-versus-alternation.md).

For the collision transfer, write u,v for the centered weight variables of the two two-block words, and let
```
f_0=4+2cosh(u+v), f_1=2(exp(-v)+exp(u)), f_(-1)=2(exp(-u)+exp(v)),
f_2=exp(u-v), f_(-2)=exp(v-u), f_i=0 otherwise.
M(u,v)_(i,j)=f_(2j−i), i,j∈{-1,0,1}.
```
The collision count is the constant coefficient of tr M^L in exp(u),exp(v). Indeed the difference of the two column sums is 2j−i along a carry edge. Every divisible difference gives a unique cyclic integer carry sequence (start at its quotient by 2^L−1 and rotate); the two extra possible constant carries ±2 require all column differences ±2 and cannot appear at the two central weights.

The matrix at the origin has eigenvalues 8,4,2, right vector r₀=(1,1,1) and normalized left vector w=(1,4,1)/6 at 8. Write λ for the continued eigenvalue and K=log(λ/8). Complementing both words makes the total Taylor series even. For reproducibility the directional derivatives of K are:
```
direction   K''    K^(4)   K^(6)
(1,0)       1/2    -1/4    1/2
(0,1)       1/2    -1/4    1/2
(1,1)       1       0        6
(1,-1)      1       0      -94
```
These use ordinary derivatives at t=0 of K(ta,tb). One exact recurrence for the table uses Taylor coefficients M_j, r_j, λ_j in t with w r_j=0 for j>0. Set v_j=Σ_(h=1)^j M_h r_(j-h)−Σ_(h=1)^(j−1) λ_h r_(j-h); then λ_j=w v_j and (8I−M₀)r_j=v_j−λ_jr₀. On the w-null space use the factors 1/4 on antisymmetric vectors and 1/6 on symmetric ones. Logarithm of Σ λ_j t^j/8 gives the table. Symmetry exchanging the words shows that the even-in-each-variable sixth derivatives are K_60=K_06=1/2 and K_42=K_24=−3/2. The fourth polynomial is exactly −(u²−v²)²/96; odd-in-each-variable sixth terms integrate to zero.

For the torus saddle, |M(iθ,iφ)|≤M(0,0). Equality in spectral radius requires equality in the nonnegative irreducible comparison and compatible phases at all loops. The 0-state loop forces θ+φ=0 modulo 2π and has phase 1; the −1-state loop then forces θ=0 and hence φ=0. This gives a uniform gap away from the origin. Near the origin K has quadratic part (u²+v²)/4. Integrate after substituting (u,v)=i(x,y)/√L; the normalized Gaussian has independent variances 2. The tr λ^L term has unit amplitude because its spectral projector has trace 1. At order 1/L the Gaussian mean of the fourth polynomial is −1/6. At order 1/L² the sixth polynomial has a minus sign from i^6 and contributes 4/3, while half the square of the fourth polynomial contributes 1/8. Analytic Taylor remainders and Gaussian tails give O(L^(-3)) relative error. Therefore the collision count is
```
8^L/(πL) [1−1/(6L)+35/(24L²)+O(L^(-3))].
```
The total word count squared is 16^L/(πL)[1−1/(4L)+1/(32L²)+O(L^(-3))]. Multiply the ratio by 2^L−1 and subtract 1 to get the claimed correction. Transfer recurrence numerics at L=40,80,120 give L²(χ²−1/(12L)) approximately 1.831, 1.611, 1.552, heading toward 139/96≈1.448. This quantifies why convergence can look slow in short exact histograms. Neither the correction nor the average law implies a prime-weighted estimate.
