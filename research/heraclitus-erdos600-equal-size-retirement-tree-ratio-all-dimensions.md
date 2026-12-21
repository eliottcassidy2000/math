# Equal-size union retirement boards always have more spanning trees

[Neményi's exact tree ratio](https://github.com/eliottcassidy2000/math/blob/a125482f84919521e67ccd34e81587c1ac2dc1ca/research/nemenyi-ternary-retirement-exact-spanning-tree-ratio.md) compares the union and XOR cores with the **same active dimension**, hence different orders. At equal order the relevant pair is U_j Cartesian K₂ and X_(j+1), as in the [radial ordering problem](https://github.com/eliottcassidy2000/math/blob/1f85547dcb256f1fe21f323f17d9030d47582c87/research/heraclitus-erdos600-subdouble-common-radial-mode-and-exact-ordering-through-24.md). The sorted Laplacian ordering remains open in general, but the tree comparison holds at **every j≥1**, and the ratio tends to **12e⁴** (about 655.18), in contrast to the growing same-active-dimension ratio.

## Exact formula

Let κ_j=(j−1)/(1−2^(1−j))−1 for j≥2. In the full j-cube, put G=(L_cube+2I)⁻¹ and g=G_(0,0)=(1−2^(−j−1))/(j+1). Ground the origin and restrict the inverse of the remaining principal matrix to the singleton names. Its eigenvalue on their constants is r₀=(j+2−1/g)/j, and on their orthogonal complement it is
```
r₁ = 2^(1−j) Σ_{k=0}^{j−2} binom(j−2,k)/(k+2)
   = 2^(1−j)[(2^j−1)/j − (2^(j−1)−1)/(j−1)].
```
The reciprocal root Green identity gives r₀ by the origin Schur complement. For r₁ use the normalized difference of two distinct singleton names in the Walsh basis. Only subsets containing exactly one of the two axes contribute, and their eigenvalues have the added mass 2. The difference is also orthogonal to the coupling to the origin, so grounding it does not change this response. The closed sum is the integral of t(1+t)^(j−2) on [0,1].

The ratio is
```
τ(U_j □ K₂) / τ(X_(j+1))
 = 12(j+1) g(1−g)(1+2r₀)
   · [ ((κ_j+3)/(κ_j+1)) (1+2r₁) ]^(j−1)
   · [ (κ_(j+1)+1)^2 / (κ_(j+1)(κ_(j+1)+2)) ]^j .
```

To verify it, write A for the grounded cube principal matrix at mass 2 and D for the singleton diagonal. The odd shore mode of L_U+2I is A+2D, with determinant det A·(1+2r₀)(1+2r₁)^(j−1). The even mode has the same grounded matrix A, but at the restored origin the diagonal is 2j+2 and couplings are scaled by √2. Its determinant is 2 det(L_cube+2I)−2 det A by the one-row Schur complement. Also det A=g det(L_cube+2I). The binary padding identity is τ(G □ K₂)=τ(G) det(L_G+2I)/2. Use it for U_j and for the j-cube, and substitute the two absolute core counts in Neményi's formula; all cube determinants and cube tree counts cancel, leaving the display.

Here 0<g≤1/2, (j+1)g≥3/4, and every factor other than 12(j+1)g(1−g) is ≥1 by positive definiteness and the explicit κ formula. This proves strict dominance without any root ordering. At j=1 the prism has 75 trees and the six-cycle has 6; these follow from the cube-padding identity and the triangle spectrum 0,3,3. As j→∞, (j+1)g→1, r₀→0, jr₁→1 and κ_j/j→1. The two factors raised to j−1 therefore tend individually to e², and the last factor tends to one. This yields 12e⁴. The conclusion pertains to the sparse ternary retirement model, not unrestricted #600.
