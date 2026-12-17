# The limiting distribution of mandatory-wall mesh rounding

The [mandatory-wall expansion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e5636bbd08ab6e3c3c6c0d23c54ae9025f9caa12/sources/fermat-artin-adaptive-third-order-and-integer-wall.md) leaves a weighted squared lattice distance at order R⁻³. That term has a clean limiting law as the integer bin count R varies. It need not converge pointwise.

Let the m segment masses be L_j, total L, and `α_j=L_j/L`. Put `β_j=L_j(bbar_j−bbar)`, so Σβ_j=0. Write `μ=L/R`. The excess of the wall-constrained optimum over the free optimum, divided by μ³, is
`Q_R= min_(r integer, Σr_j=R) Σ (r_j−Rα_j−β_j)²/L_j + O(1/R)`.
For sufficiently large R the minimizer has positive coordinates, so the lower bound r_j≥1 is automatic.

## Full law for one irrational wall

Let α=L₁/L and suppose α is irrational. Set `K=1/L₁+1/L₂`. Then
`Q_R = K dist(Rα+β₁, Z)² + O(1/R)`.
The limiting CDF at t between 0 and K/4 is **2√(t/K)**, and its mean is **K/12**. The infimum and supremum of subsequential limits are 0 and K/4. In particular, there is no wall-dependent fixed third coefficient. If α has denominator q, the law is instead the uniform multiset of the q values `K dist(j/q+β₁,Z)²`; its dependence on the shift need not disappear. These statements follow by irrational rotation equidistribution or exact periodicity, respectively.

## Small-penalty law for multiple walls

Let d=m−1 and suppose 1,α₁,…,α_d are rationally independent. Subtract the integer vector R e_m from the target. The resulting orbit on the torus of the zero-sum hyperplane modulo `Λ={z∈Z^m:Σz_j=0}` is equidistributed by the geometric-series test on every nontrivial character. Equip the hyperplane with the weighted squared norm `Σ z_j²/L_j`. Thus the limiting law is squared distance of a uniform torus point from Λ. The shift β does not change it.

For t up to one quarter of the shortest squared lattice-vector length, the metric ball injects into the torus except on null boundary sets. In the basis e_i−e_m the Gram matrix is `diag(1/L_i)+(1/L_m)11ᵀ`, with determinant `L/∏L_j`. The shortest squared length is `min_(i≠j)(1/L_i+1/L_j)`: every nonzero zero-sum integer vector has a positive and a negative entry, and e_i−e_j attains the lower bound. Therefore on that whole small-t range the exact limiting CDF is

`vol(B_d(1)) · sqrt((∏ L_j)/L) · t^(d/2)`.

Exactly resonant mass fractions need not fill this torus. Thus equidistributing a scalar grid and equidistributing its unavoidable integer-allocation defect are two distinct problems. This measures the scalar mandatory-wall model; it neither replaces the source's common normalization nor proves an arithmetic estimate.
