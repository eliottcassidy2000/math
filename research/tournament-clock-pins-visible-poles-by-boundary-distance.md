# The distance to a free boundary forces visible clock poles

The [scalar two-pin decoder](https://github.com/eliottcassidy2000/math/blob/97537bd96e27c6d68e6def9e9ef19aa081018e40/research/tournament-clock-two-pin-baseline-and-cost-coded-identification.md) must handle an invisible eigenmode. For arbitrarily many pins there is a structural lower bound on the number of visible poles, and a sharp classification of when only one pole can be visible. A long run of pinned bonds cannot hide behind one marked scalar.

Let P be the d pinned labels in physical order, F the nonempty free set, A the known Dirichlet tridiagonal matrix, G=A⁻¹, and R the positive diagonal reciprocal speed matrix on P. Let b_F>0 be the free cost source, u=G_PF b_F, and v=R^(1/2)u. The curvature part of the scalar response sees exactly the eigenvalues of K=R^(1/2)G_PP R^(1/2) having a nonzero v-projection. Define boundary pins to be the pins immediately adjacent to at least one free site.

## An inverse Jacobi matrix turns the source into a boundary pulse

Set J=K⁻¹. The Schur complement identity gives
```
 J = R^(-1/2)(A_PP−A_PF A_FF^(-1) A_FP) R^(-1/2),
 Jv = −R^(-1/2) A_PF A_FF^(-1) b_F.
```
The first matrix is symmetric Jacobi on the **ordered pinned labels** (positive definite with strictly negative neighboring entries). Consecutive pins either already share a bond in A, or a free interval between them links them through its strictly positive Green kernel. Nonconsecutive pins cannot link across a third pinned site. The second identity follows by block multiplication of A G=I. Its right side is nonnegative and is strictly positive exactly on boundary pins. Multiplying the spectral source by the invertible J leaves the visible eigenspaces unchanged.

For w=Jv, each multiplication by J propagates support at most one step along the pinned order. At a site at distance h from the boundary set, (J^a w)_i=0 for a<h, while (J^h w)_i≠0: every shortest contributing walk consists of h neighboring steps with the same sign (−1)^h and a positive initial value. Thus the first arrival cannot cancel. If D is the maximum distance, the successive vectors w,Jw,…,J^D w are independent, as witnessed by a row at each distance. The number of visible poles equals their full Krylov dimension and is at least **D+1**.

A leading or trailing pinned run of length L supplies at least L visible poles. An interior pinned run of length L supplies at least ceil(L/2). In particular if all pins form one end run, every pole is visible without a new cost probe. For a centered interior run with reflected rates and free costs, the symmetric source kills all antisymmetric modes, and symmetric dimension is ceil(L/2). The boundary-distance lower bound then proves equality, so the interior result is sharp.

## When exactly one pole can be visible

The positive v can have a single spectral component only if Jv is a positive scalar multiple of v. Because the latter has every entry positive, this requires **every pinned bond to touch a free bond**: interior pin runs have size at most two and an end run at most one. Conversely, if this geometric condition holds, then w₀=G_PP⁻¹u has all entries positive, and choosing
```
  R_j = ρ (w₀)_j / u_j
```
gives K v=ρ v and exactly one visible pole at any desired positive ρ. These choices describe the actual inverse-speed profile. They can be used in a marked phase by fixing those pins at the chosen speeds and allowing the other bonds to remain free locally. Thus the patterned support condition is both necessary and sufficient for a rank-one baseline read in this sense.

This extends the two-pin invisible-pole exception without claiming that arbitrary choices of speeds hide modes whenever the geometry permits it. It also quantifies why a named endpoint cost probe can add information absent from a centered baseline read.

## What three older boundary reads preserve

- The [Petersen seam trade](https://github.com/eliottcassidy2000/math/commit/17b076fe9af6d3671fd7ce07fd166a0f82ad17a1) hides a three-switch change even after adding all overlap counts. The analog here is explicit: a centered reflection-invariant pulse can hide every antisymmetric mode, whereas a single end pulse cannot hide any. It is an observation contrast, not a correspondence between their hidden dimensions.
- The [hidden-digit cycle transfer](https://github.com/eliottcassidy2000/math/commit/f99c07d73e665571f9adae1bb187cba5f187b476) prices the first surviving product along a marked chain. Here the chain test is the first nonzero coefficient (J^h w)_i: each nearer power vanishes and every shortest marked route contributes with the same sign, so there is no cancellation at the threshold.
- The [paired black-leaf spectrum audit](https://github.com/eliottcassidy2000/math/commit/21660434c1770f09e204d64cf7013badd38f6e74) keeps the boundary measurement apart from the law used to sample states. In this clock, changing the positive free costs changes the pulse weights but cannot remove a first arrival on its new support. Permitting a signed source would invalidate that argument and could cancel equal-length arrivals.
