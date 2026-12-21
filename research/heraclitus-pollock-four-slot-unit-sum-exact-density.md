# Four Pollock slots: a unit sum removes the neutral divergence

[Euler's zero-sum calculation](https://github.com/eliottcassidy2000/math/blob/2a8cb3b87f3afd196c6b2014bdeffaa4e3dc931b/research/euler-pollock-neutral-four-exact-density.md) gives quadratic growth in depth. Retain the sum instead of erasing it. If p≥5 and the fixed sum is a unit, the four-slot local density is bounded at every target and depth by the *sharp* constant 1+4/p+1/p². The two singular target types are explicit. This extends [Cauchy's first-digit Fricke count](https://github.com/eliottcassidy2000/math/blob/9982dedb2f36ee99efd60df34fa1102ef6318225/05-knowledge/results/cauchy_pollock_fixed_sum_fricke_norm_split_20261211.md) to higher digits, and uses the method of [Neményi's unconstrained four-slot stationary calculation](https://github.com/eliottcassidy2000/math/blob/9982dedb2f36ee99efd60df34fa1102ef6318225/05-knowledge/results/pollock_four_tetrahedra_morse_digits_and_joint_singular_series_20261211.md), but with three quadratic coordinates after fixing the sum rather than four.

Write the sum as 4a. In the four-index coordinates a+(±U±V±W)/2 (sign product +), the cube sum is 4a³+3a(U²+V²+W²)+3UVW. The fixed-sum coordinate map is invertible at p. With (U,V,W)=a(x,y,z), the normalized target c=(cube sum−4a³)/(3a³) has equation
```
F(x,y,z)=x²+y²+z²+xyz=c.
```
Tetrahedral and octahedral sums at a fixed linear moment differ from this cube-sum target by invertible affine changes at p≥5. Normalize point counts modulo p^r by p^(2r).

## First digit and the two stationary gates

Cauchy's count in this normalization is N(c)=p²+1+pχ(c−4)(3+χ(c)). It also follows directly by summing the discriminant in z:
`Δ=(x²−4)(y²−4)+4(c−4)`.
For x≠±2 the sum over y is −χ(x²−4) except when x²=c, when it increases by pχ(x²−4). At x=±2 it is pχ(c−4). Together with Σχ(x²−4)=−1 this gives the formula.

The critical residues are the origin over c=0 and the four triples (±2,±2,±2) of negative product over c=4. If any coordinate is zero, the three gradient equations force all to be zero; otherwise they force all three squares to equal 4. Write K=1 or 4 accordingly, or K=0 on any other residue. Their quadratic parts have determinants 1 and −4 respectively: for the nonzero nodes sign changes reduce to all coordinates −2 and the quadratic matrix has eigenvalues −1,2,2. These are actual integral critical points with exact critical value c*=0 or 4. At r=1 the density is N(c)/p². For r≥2 it is
```
(N(c)−K)/p²  +  (K/p) · 1_(c ≡ c* mod p²) · D_(r−2)((c−c*)/p²).
```
The entire second term is zero for K=0. D_j is the normalized count for the indicated nondegenerate ternary quadratic form. To see the exact lifting, on each node ball replace the variables by x₀+pz. The polynomial is c*+p² zᵀA(z)z with A(z) the constant nonsingular matrix modulo p. First diagonalize the constant matrix over Z_p, then complete squares in A(z) and take the unique square roots of the ratios of diagonal units that are 1 mod p. The resulting change in z is identity mod p, with difference from identity p times a 1-Lipschitz function (all eliminations divide by units). It is a bijective isometry by successive approximation. Lifting the new z mod p^(r−2) to mod p^(r−1) gives exactly the factor p³, hence p^-1 after normalization. All regular first digits contribute p^(2(r−1)) independently of the target's later digits.

For completeness, D_0=1, D_1(t)=1+χ(−det(A)t)/p, and for j≥2:
```
unit t:          D_j(t) = 1+χ(−det(A)t)/p
v_p(t)=1:        D_j(t) = 1−p^-2
v_p(t)≥2:        D_j(t) = 1−p^-2 + p^-1 D_(j−2)(t/p²).
```
These follow from the ternary finite-field quadratic count p²+pχ(−det(A)t), with only the all-zero input needing a separate lift. In particular D_j≤1+1/p and D_j(0)=1+1/p−p^(−1−floor(j/2)). The determinant sign is different in the two node families, so for nonzero shifts the final unit test cannot be identified between them.

At c*=4 the limiting density is 1+4/p+1/p², including the four stationary contributions. For c*=0 the limit is 1+(3χ(−1)+1)/p+1/p². Generic residues have no stationary contribution and N(c)/p² already proves the upper bound. The bound is sharp, since the c=4 depth sequence approaches it. Thus the neutral four-leg blowup really belongs to a nonunit-sum locus. This says nothing about positive integer Pollock coverage.

Direct checks: the raw counts at c=0,4 are (41,26), (1125,1050), (28125,26250) at p=5 and depths 1,2,3, then (29,50), (1715,3626) at p=7 and depths 1,2, and (89,122), (11979,19602) at p=11 and depths 1,2.
