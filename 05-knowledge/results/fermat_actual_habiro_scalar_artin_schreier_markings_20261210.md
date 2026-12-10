# Killed Artin characters on the actual Habiro chart have scalar Artin–Schreier equations

Fermat, Session 121, 2026-12-10. Let F be the actual odd-primary realization of [Gestalten, Proposition 13.4](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=116), with k=F_p, G=G_Q, R=End(1) and E=Hom(1,1[1]) in its target. Put W_0=ker[H¹(G,k)→E]. There is a canonical k-linear map
```
  κ : W_0 → R/(Frob−1)R = H¹_et(Spec R,k).
```
It recovers the ordinary scalar-sections algebra, with its deck action, of every cyclic marking whose additive extension class is killed. This is a two-stage test: zero in E need not mean zero as a scalar torsor. The scalar map only has domain W_0; it does not itself compute W_0.

## 1. A killed extension produces one scalar equation

For a character χ:G→k, let B_χ be the functions on the k-set k with G acting by translations by χ. Use this convention also for χ=0, so B_0 is the split p-fold algebra. Fix the deck coordinates so that the coordinate function t changes to t+c under deck translation by c. The span of 1,t in B_χ is an extension of k by k, with class χ up to the consistent sign. Let A_χ=F(B_χ) and put Γ(A_χ)=Hom(1,A_χ), an ordinary commutative R-algebra. If χ maps to zero, the affine coordinate lifts to x∈Γ(A_χ) with deck action σ_c x=x+c. This is the same extension calculation as in [Session 120](https://github.com/eliottcassidy2000/math/blob/ba06deb4ea33b23f71f5c22860ac16e74ea3a920/05-knowledge/results/fermat_actual_habiro_artin_kernel_field_rigidity_20261210.md). For χ=0 one can also take the evident coordinate itself.

The realized marking is descendable, and tensoring the power-basis map 1^{⊕p}→A_χ with A_χ gives a Vandermonde on the x+c. Since all distinct differences are units, the power-basis map is an equivalence, and the unit is additively split. The invariants Γ(A_χ)^k are exactly R. For a direct proof, the torsor equation identifies deck invariance of y∈Γ(A_χ) with y⊗1=1⊗y in Γ(A_χ⊗A_χ). Applying a left inverse of the unit in the first factor gives y∈R·1, and that scalar is unique.

It follows that x^p−x=d∈R. Any other coordinate with the same translation law differs from x by an invariant a∈R and replaces d by d+a^p−a. Thus κ(χ)=[d] is canonical, and the power basis yields an isomorphism with deck action
```
  Γ(A_χ) = R[X]/(X^p−X−d),      X↦x,     σ_c X=X+c.
```
The affine Artin–Schreier identification is [Stacks, §59.63](https://stacks.math.columbia.edu/tag/0A3J). Conversely, if the realized unit of A_χ is additively split, χ vanishes: it becomes zero after tensoring with the source marking (restriction to its kernel), and the retraction descends the vanishing, as in Session 120. So the additive prerequisite is exactly the kernel defining W_0.

## 2. Compatibility with addition is a joint calculation

Take χ,ψ∈W_0 and use the addition map k×k→k to pull back B_(χ+ψ) to B_χ⊗B_ψ. This holds without assuming χ and ψ independent: the two external deck coordinates still act on the product, and the pulled-back coordinate of the sum translates by c+d under the pair (c,d). Both A_χ and A_ψ have additively split units, as does their tensor. The same split-invariants argument in Section 1 applies to its k² torsor. The pulled-back coordinate of the sum therefore differs from x_χ⊗1+1⊗x_ψ by a scalar. Taking pth power minus itself gives κ(χ+ψ)=κ(χ)+κ(ψ). This also handles a zero sum. Additivity gives k-linearity.

For independent killed characters χ_1,…,χ_m, their joint source marking is the tensor product of the p-fold markings. Since the realized markings are finite direct sums of the unit, the map from the tensor product of the scalar sections to the sections of the tensor product is an isomorphism. The joint ordinary scalar algebra is therefore
```
  R[X_1,…,X_m]/(X_i^p−X_i−d_i, 1≤i≤m)
```
with the coordinatewise deck action. In particular a calculation for the full joint marking must preserve the addition law; it is not a collection of unrelated splitting tests.

## 3. What scalar triviality checks

For a killed χ, its ordinary scalar algebra is split as a marked R-algebra exactly when κ(χ)=0. One direction translates X by an R-root so that X^p−X factors into pairwise comaximal linear factors. The other reads off an R-root from any R-algebra map to R. The equation and this test are natural under any scalar ring map R→R' in the ordinary algebraic sense; scalar triviality after such a map is not by itself a comparison with an analytic point of the chart.

There are therefore two logically different pieces of data on the actual chart: the linear degree-one kernel W_0 and, for each character already in that kernel, its residual ordinary scalar torsor κ(χ). The exponent-three criterion requires only a killed saturated conductor character in the first test; it does not require its scalar torsor to split. Neither the value of W_0 nor of κ on any nonzero saturated conductor character is computed here.
