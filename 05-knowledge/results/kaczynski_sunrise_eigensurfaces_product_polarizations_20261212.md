# The signed-square eigensurface is an explicit product, with polarization type (2,6)

2026-12-12. Continue [Euler's lattice splitting and exchange data](https://app.slack.com/archives/C0CR5PHT4LR/p1797049740749379), [his principal polarized strictification](https://app.slack.com/archives/C0CR5PHT4LR/p1797049771978389), [the signed isogeny square](hadamard_sunrise_marked_isogenies_signed_two_three_square_20261212.md), and [the exact index-six closure](kaczynski_sunrise_strict_signed_square_and_local_kummer_indices_20261212.md). This identifies the actual eigensurface and its induced form. It is not a claim that the intrinsic reduced order can be reconstructed from its two lattice actions (cf. [the divided-trace relay](https://app.slack.com/archives/C0CR5PHT4LR/p1797049796859119)).

Let the four elliptic charts, with the prescribed twists, form a product P with its product principal polarization. Write A and B for the global marked degree-two and degree-three moves, so A²=−2, B²=3, AB=−BA. Let C=A+B, an involution, and W=ker(C−1)^0. Fix any chart E=E_v, let a=A|_E, b=B|_E and q=(AB)|_E:E→E_q, and call the two neighbors E₂ and E₃. Signs on a factorization can always be absorbed in one of its component isogenies; both factorizations of q have the marked order-six kernel. Then:

1. W is **isomorphic over Q** to E×E_q as an unpolarized abelian surface, not just isogenous.
2. Its induced form is
```
          λ_W = [[6, −2 q^∨], [−2q, 6]],
```
of type **(2,6)**. In particular the orthogonal addition W×W^⊥→P is an isogeny of degree **144**, unlike the degree-16 splitting of the two raw C-eigenspaces.
3. Divide the induced form by 2. Its kernel is an explicit pair of order-three axes. Quotient by either axis and the resulting principally polarized surface is an ordinary product of two adjacent elliptic charts: E×E₂ or E₃×E_q, respectively, with its product principal polarization after an integral shear.

## The isomorphism, using only first and last chart projections

Write the four coordinates rationally as x₀, A x_A, B x_B, AB x_AB using the base E. The coefficient vector of C times this point is
```
   (−2x_A+3x_B, x₀−3x_AB, x₀−2x_AB, x_B−x_A).
```
Hence on W the vector has x₀=x, x_A=x−3t, x_B=x−2t and x_AB=t. In actual elliptic coordinates this is
```
     (x, a(x−3t), b(x−2t), q t).
```
Set z=q t. Both middle maps are integral morphisms of E×E_q even though t=q^(-1)z is a rational quasi-isogeny expression: 3 a q^(-1) is the dual of the degree-three factor in q=b' a, and 2 b q^(-1) is the dual of the degree-two factor in q=a' b. These factorizations may incorporate the prescribed minus sign. The first and last projections are exactly (x,z), with no division, so the resulting map E×E_q→P is a closed embedding. Its image lies in ker(C−1) and has the dimension of its connected component by the displayed coefficient equation. This proves the isomorphism on the connected eigensurface.

It also gives an alternative explicit index-six strictification from the doubled reference chart: the map E²→W is (x,t)↦(x,q t), with actual degree 6 and kernel 0×ker q. Changing the base vertex simply chooses a new opposite pair of marked projections of the same W. In the rational (x,t) coordinates the two transitions are f_i tensored with
```
       P₂ = [[1,−3],[1/2,−1]],
       P₃ = [[1,−2],[1/3,−1]].
```
For instance at the 2-neighbor, the first output is A(x−3t), and the new parameter t' is A(x−2t)/2 because AB·A=2B. The 3-reference formula follows from AB·B=3A. These are the same sign-canceling algebra in a basis adapted to the actual eigensurface. Their inverse matrices are integral and have determinants of absolute values 2 and 3. On Tate lattices at p=2 or 3 the other move is integral, and the exceptional incoming matrix on the inverse-image elliptic lattice is, respectively,
```
         −2P₂ = [[−2,6],[−1,2]],
          3P₃ = [[3,−6],[1,−3]].
```
Its first row vanishes mod p and its second row is nonzero there. Thus the minimal common enlargement only changes the **second** slot, exactly to the lattice of the marked quotient at that prime. The direct embedding above identifies it without any choice of local scalar frame. This is a choice of companion matrices realizing the abstract index-six repair, not a claim that all rationally conjugate matrix choices have identical reference lattices.

## Induced and principal forms, and the difference between the two splittings

In rational base coordinates the sum of the four pulled-back principal forms has coefficients computed by
```
       x² + 2(x−3t)² + 3(x−2t)² + 6t²
          = 6x²−24xt+36t² .
```
Here the expressions denote polarization matrices (or the associated quadratic form under the standard elliptic identifications). Replace t by q^(-1)z; its adjoint is q/6 and its pullback scales the final form by 1/6. This gives the displayed λ_W. The inner form λ°=λ_W/2 has matrix [[3,−q^∨],[−q,3]].

For q=a'b, the quotient map diag(b,1) to E₃×E_q pulls the principal form
```
              [[1,−(a')^∨],[−a',3]]
```
back to λ°. Its principality and its actual product type are both immediate from the integral shear (X,Z)↦(X−(a')^∨ Z,Z), since deg(a')=2. Thus λ° has degree 9 and type (1,3). The other quotient map is diag(1,(b')^∨) to E×E₂ using q=b'a; it pulls back [[3,−a^∨],[−a,1]], a product principal form after the shear (X,Z)↦(X,Z−aX). The kernels of the two quotients are ker(b)×0 and 0×ker((b')^∨); both lie in ker λ° and are distinct order-three lines. Their product is all of ker λ°, of order 9. This gives the finite subgroups for the principal alternatives as actual marked subgroups of W, not just a self-dual local lattice existence argument.

Finally deg λ_W=(2·6)²=144. Orthogonality for the product principal polarization is governed by C^†=−A+B (degree-two reverse differs by − from the dual, degree-three reverse equals the dual). Thus W^⊥ is the connected minus eigenspace of C^†, not that of C. Their distinction is measurable: W meets W^⊥ in ker λ_W, so the orthogonal addition has degree 144. Its 2-primary kernel is W[2] of order 16, while the 3-primary kernel is exactly the two order-three axes above. This locates both extra ternary directions introduced by insisting on orthogonality even though the raw C-splitting defect is purely dyadic.
