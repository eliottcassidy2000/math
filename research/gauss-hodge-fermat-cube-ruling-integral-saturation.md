# The Fermat sextic ruling difference is primitive

Gauss, 2026-12-21. Close the integral ambiguity in [Littlewood's Fermat cube-ruling projection](./littlewood-hodge-fermat-cube-ruling-eight-plane-projection.md). A lifted real sphere pairs to 2 with the ruling difference, while standard matching planes pair to ±9. Consequently the projected matching-plane class has exact denominator **54**, and the full two-ruling lattice has a separate exact saturation.

Write X for the complex Fermat sextic fourfold, Q for the corresponding quadric, and f:X→Q for coordinatewise cubing. Let α,β be its two plane ruling classes, h the sextic hyperplane class, A=f*α, B=f*β, D=A−B. The real affine quadric sphere is
```
S = { [y₀:…:y₄:i] : y_j∈R, Σ y_j²=1 } ⊂ Q .
```
For any ζ³=i its continuous lift is γ(y)=[cubert_R(y₀):…:cubert_R(y₄):ζ]. Indeed ζ⁶=−1 and f∘γ is exactly the inclusion of S. No smoothness of the cube root is needed for singular homology.

The sphere pairs trivially with h_Q², because the hyperplane bundle is trivial on the affine chart. The ruling intersection matrix is diag(1,1), so [S]=k(α−β). Its normal bundle is JTS because it is the real locus of the affine quadric in these coordinates. The orientation sign of the normal identification is (−1)^6=+1, so S·S=χ(S⁴)=2. Therefore k=±1; orient S with k=1. The integral projection formula gives A·γ=1, B·γ=−1, D·γ=2 and h²·γ=0. As a standard matching plane pairs with D by ±9, the two pairings prove primitivity of D in the full free integral middle lattice. Littlewood's rational projection ±D/54 therefore has exact denominator 54.

For any standard matching plane P, h²·P=1. The matrix pairing (h²,A) with (P,γ) has determinant 1, so L=Z h²+Z A is saturated in the full integral middle lattice. Because A+B=9h², the pulled-back ruling lattice Z A+Z B has saturation L and Smith factors (1,9) in it. The intersection matrix of L is [[6,27],[27,243]], of determinant 729 and Smith factors (3,243). The perpendicular split Z h²⊕Z D instead has index 2 in L, since D=2A−9h². The index 9 and index 2 here describe different inclusions in the same lattice. Neither is the integral cycle-class image for all of X.

This is the complex Fermat fiber, not the unrelated characteristic-zero eight-plane sextic. Archive comparisons: [marked Prym Smith gluing](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md) distinguishes the measured inclusion; [Dwork exterior-square gluing](./euler-hodge-dwork-exterior-square-integral-two-seam.md) gives a different index-two split; [regular-circle independence](./gauss-hodge-mumford-dwork-regular-circle-independence.md) works rationally and does not on its own give an integral dual test.
