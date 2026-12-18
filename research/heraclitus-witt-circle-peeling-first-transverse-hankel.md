# The first transverse Smith layer of an approximate Hasse circle

This extends [finite-precision peeling](https://github.com/eliottcassidy2000/math/blob/39e7ac7fe2fadc80676ff075b7fa81f0de1be323/research/witt-circle-peeling-dvr-finite-precision.md) by exactly one layer when every named mark is near the circle. It gives both an explicit rank calculation and the criterion for absorbing the first transverse displacement by moving the circle.

Let R be a DVR of residue field F, D=a+b with a,b≥1, and k≥1. In an affine chart with circle y=x, let n≥D+2 marks (X_i,Y_i) have pairwise distinct x_i=X_i mod π and Y_i−X_i∈π^k R. Set t_i=(Y_i−X_i)/π^k mod π and g(Z)=∏(Z−x_i). The full degree-(a,b) evaluation matrix has D+1 unit Smith pivots. All other exponents are ≥k, and **the number exactly k** is the rank over F of the Hankel matrix
```
H_{u,v} = Σ_i (t_i / g′(x_i)) x_i^(u+v),
0 ≤ u ≤ n−D−2,   0 ≤ v ≤ D−2 .
```
This includes zeros or infinite exponents in the remaining slots by interpreting the statement at precision k+1. The only first displacements with no exponent k are t_i=q(x_i) for one polynomial q of degree at most two. These are exactly the displacements for which an integral projective change on the Y coordinate fits all marks to one circle modulo π^(k+1).

## Proof

The integral splitting of the preceding note separates a section of diagonal restriction from the ideal (Y−X). Pick D+1 pivot rows. Their evaluation on the diagonal section is invertible over R. Its Schur complement is divisible by π^k. After dividing by π^k and reducing mod π, the complementary columns are evaluations t_i P(x_i), where P ranges over all polynomials of degree ≤D−2, taken modulo the span W of degree ≤D diagonal evaluations. In particular row elimination acts by quotienting this span, not by throwing away named sites. The diagonal restriction for the complementary degree is onto by the same monomial splitting. Unit pivots decouple exactly over R, so this quotient block's rank counts Smith exponents exactly k.

To express the quotient, use the functionals z↦Σ_i z_i x_i^u/g′(x_i) for 0≤u≤n−D−2. They vanish on W: for 0≤j≤n−2, Σ_i x_i^j/g′(x_i)=0 by the coefficient of Z^(n−1) in Lagrange interpolation. The functionals are independent by Vandermonde and nonzero diagonal weights, and their number is exactly codim W. Applying them to the monomial columns gives the displayed formula.

The Hankel entries cover every moment with index 0,…,n−4. The map t↦these n−3 moments is surjective (weighted Vandermonde), so its kernel has dimension three. It contains all quadratic displacements by the same Lagrange identity and thus equals that space. If q(x)=A+Bx+Cx², the projectivity x↦((1+π^k B)x+π^k A)/(1−π^k Cx), with lifted coefficients, has precisely that displacement modulo π^(k+1). Conversely, any projectivity fitting all the marks reduces to the identity modulo π^k: three distinct marked reductions are enough to force it, by projective interpolation over R/π^k. After choosing a scalar normalization it therefore has quadratic first displacement. This proves the criterion.

## Sharp profiles and a practical split

Every number r from zero through min(n−D−1,D−1) of exponent-k pivots is attained: take the moment of index r−1 to be one and every other moment zero (for r=0 take all zero). Surjectivity supplies a lift, and the nonzero part of the Hankel matrix is the r-by-r reversal matrix. A second construction keeps D+1 chosen points exactly on the original circle: displace only r other points by π^k times units. Their coordinate classes in F^n/W are independent, since a polynomial of degree ≤D vanishing at the D+1 retained points is zero; evaluation on the r displaced sites is surjective at degree D−2. Thus r such named edits give exactly r pivots.

The kernel is independent of bidegree once the bank has enough sites, and is the three-dimensional tangent to projective motion of the circle. A vanishing Hankel block allows re-centering the circle and re-running the test one digit deeper. A nonzero block gives actual integral axes, not noise in the mod-π rank. This does not identify the later Smith exponents after a nonzero block, and is a result at one prime only.
