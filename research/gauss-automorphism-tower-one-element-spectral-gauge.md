# One element fixes every observable correction in the repeated-rank tower

Gauss, 2026-12-21. Continue the [full-center and X-seam correction](./automorphism-tower-kernel-full-center-and-characteristic-x-seam.md) and the [pure-shear reconstruction of the center map](./weil-automorphism-tower-repeated-rank-quotient-lift-obstruction.md). Once a proposed middle automorphism passes the latter test, it no longer needs a simultaneous search for a section correction across all group generators. One fixed mixed linear element determines the correction modulo the *entire* invisible kernel. After that, every remaining equation is a read-only check.

## The element

Use G=M₁, Z=ker j₁=W⊕T with dim W=2 and dim T=5, and E=C/Z=E₀⊕L, where E₀=V⊕<x> and L is the old natural mark U₀⊗f. Two available changes in [the marked-middle action](./automorphism-tower-twisted-middle-marked-automorphisms-reduction.md) are the following.

* The pure GL(T) section acts as its named matrix on T and fixes W and E. This is the center-action section with zero additional center shear.
* Conjugation by the old GL(U₀) in M, viewed as an element of Aut(M)_C and then G, acts naturally on L. It fixes Z and E₀: it commutes with D and the X middle factor.

Take their product g. On T select the companion matrix for P=X⁵+X²+1. On L choose an irreducible characteristic polynomial Q, not X+1 and different from P; at equal rank five take the reciprocal Q=X⁵+X³+1. Both displayed quintics have no linear factor and have remainders 1 and X+1, respectively, modulo X²+X+1, hence are irreducible over F₂ (a reducible quintic has a factor of degree ≤2). Their nontrivial roots have order 31. Only the indicated actions on Z and E are needed; no assumption about the order of g in G is necessary. The two nontrivial actions have disjoint spectra despite the repeated linear rank.

## Solve once, then only check

Write A_g=ρ_E(g), B_g=ρ_Z(g) and δ_g:E→Z for the shear block in any linear section. For η preserving the marked image, write v for the induced map on E and suppose the pure-shear test has given an invertible center intertwiner α. Put h=αk for the correction block h. The equation at the single chosen g reads
```
k A_g + B_g k = δ_g + α⁻¹ δ_(ηg) v.
```
Decompose Hom(E,Z) using E₀,L as source and W,T as target. On E₀→W the left side is zero. On E₀→T it is multiplication by I+B_g|T; on L→W it is precomposition by I+A_g|L. Both are invertible. On L→T its nullspace is Hom_{F₂[X]}(L,T)=0 by coprimality of P and Q, so this square linear operator too is invertible. Thus the E₀→W component of the right side must vanish, and the other three blocks give a unique correction after setting k|_(E₀→W)=0.

The homogeneous freedom is exactly Hom(E₀,W), of dimension 2m+2. Every such map is a G-intertwiner, because E₀ is also the coinvariant quotient and W is fixed. Changing the suppressed block therefore cannot change the residual at **any** other generator. Check the one recovered representative on those generators. If one fails, that generator and g are an exact certificate that no section correction can lift η with the reconstructed α. If all pass, every one of the 2^(2m+2) gauge choices gives a lift. This works either in G or in the descended joint-action quotient after its pure-shear checks.

At equal rank the mixed element determines 5(m+1)+10+25=5m+40 correction coordinates. It does not force all candidate η to lift, classify their group, or implement a recurrent machine step.

## Closed reconstruction after the relation-space test

At equal rank, put S(k)=B_g k A_g⁻¹, let D be the right side above postcomposed with A_g⁻¹, and let Π=Σ_{i=0}^{30}S^i. Then S³¹=I and Π is exactly the projector onto the invisible gauge. Since
```
(I+S)(S+S³+…+S²⁹) = I+Π,
```
the zero-gauge correction is simply k=(S+S³+…+S²⁹)D. This uses 15 transported copies of a single measured block. [Euler's simultaneous vanishing result](https://github.com/eliottcassidy2000/math/blob/7af829df661a49ae2b4318ece301880472bbdf97/research/euler-automorphism-tower-repeated-rank-quotient-coboundary-vanishes.md) shows that after the full named relation-space test succeeds, this explicit correction automatically passes the remaining generator checks in the actual tower. The formula supplies the witness, rather than only its existence.

## Three archive parallels

* [Named Prym CRT gluing](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md): separated spectral labels permit inversion, but the integral seam cannot be discarded. Here the common trivial spectral part is retained as the exact gauge.
* [K₄ syndrome readout](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md): solve identifiable directions first, then see whether the unresolved choices can change the remaining checks. The kernel here is genuinely invisible to *all* generator equations.
* [Ramified Frobenius atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), A05: distinguish compatible matrix transport from independent scalar readings. The two polynomials here are chosen on one paired action, not independently matched spectral lists.
