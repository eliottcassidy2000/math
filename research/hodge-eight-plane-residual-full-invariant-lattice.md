# Full invariant cohomology lattice of the generic eight-plane residual surface

[Euclid's rank-five boundary lattice](https://github.com/eliottcassidy2000/math/blob/ad150a202c6bb5be38f0cb85f146a7a3f5e8aaa3/research/hodge-eight-plane-boundary-quartic-fiber-lattice.md) lives inside a much larger cohomology lattice. On a general smooth residual (2,2,4) surface S the simultaneous sign involution τ is free. For Y=S/τ, the integral comparison is

    H²(Y,Z)_free ≅ U^19 ⊕ E₈(−1)^6 ,
    H²(S,Z)^τ   ≅ U(2)^19 ⊕ E₈(−2)^6 .

Here U is the unimodular hyperbolic plane and (2) scales the form. The lift of any invariant integral cohomology class exists over Y, not merely a rational class or twice an integral class. Its orthogonal complement in H²(S,Z) has discriminant group (Z/2)^86. None of this produces a supporting correspondence for the eight-plane residue.

## Freeness and the descent edge

In P⁵ the projective fixed locus is X=0 or Y=0. On either fixed plane the three quadrics Q_i restrict to the squares of the three surviving coordinates. The points fixed in the residual surface must also lie on the plane sextic cut by F, and their net parameter is the image of that plane sextic under the finite square map. Its image has dimension at most one. Hence both fixed loci are avoided for general parameter in P². Use the smooth generic (2,2,4) residual surface and the net description in [the source instance](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/why.md).

Lefschetz gives π₁(S)=0. The Cartan–Leray spectral sequence for the free involution has E₂^{p,q}=H^p(C₂,H^q(S,Z)). The edge H²(Y,Z)→H²(S,Z)^τ is onto: from (0,2) the possible targets are (2,1)=0 and (3,0)=H³(C₂,Z)=0, and there are no other differentials. Its kernel is (2,0)=H²(C₂,Z)=Z/2, which likewise survives. Thus the free integral quotient identifies via pullback, multiplying intersection numbers by the degree two of the covering.

## Parity and signature of the quotient

The hyperplane bundle is linearized by the ambient sign action, so descends to a line bundle h. All three defining equations are invariant, while the determinant of the ambient linear representative diag(1,1,1,−1,−1,−1) is −1. Equivariant adjunction therefore gives K_Y=2h+η in additive line-bundle notation, where η is the nontrivial two-torsion character bundle of the connected double cover. Its torsion component has zero intersection with an integral class; Wu's formula makes the free intersection pairing even. Poincaré duality makes it unimodular.

On S the total Chern class is (1+H)^6/[(1+2H)^2(1+4H)]. Thus K_S=2H, c₂(S)=11H² and H²=16. This gives e(S)=176 and signature −96, and the étale quotient has e(Y)=88 and signature −48. Since b₁(Y)=0, the free rank of H²(Y) is 86, with signature (19,67). The classification of indefinite even unimodular lattices now gives the displayed decomposition. The invariant sublattice upstairs is primitive, as the kernel of τ−1 on a free group. Its discriminant group is (Z/2)^86; the complementary anti-invariant lattice has the same underlying group with opposite discriminant form by unimodularity upstairs.

## What the boundary half-sums descend to

Let C₀,…,C₇ and U₀,…,U₃ be the labeled boundary classes in Euclid's note. Its half-sum basis consists of honest invariant cohomology classes, so it descends integrally to H²(Y)_free; no extra factor two is needed. Because it is algebraic and the pullback respects Hodge types, it gives algebraic free classes on Y by the integral (1,1) theorem. The descended form is half the upstairs form. For the generated rank-five lattice itself the primitive anti-invariant generator is A=C₃−C₄, of norm −8, and the fixed/anti orthogonal sum has index two. Indeed (U₃+A)/2=C₃ glues the two banks and their discriminants are (−1024)(−8), while the rank-five determinant is 2048. This index two is distinct from the index eight of boundary orbit sums inside the fixed boundary lattice. Neither is a saturation assertion for all algebraic divisors on S.

The distinction mirrors the atlas's [ordered-prime hexagon](https://github.com/eliottcassidy2000/math/commit/1612d4d845f9293f51aba11befd50cae6551d0ab), [integral overlap bit](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3), and [Newton baseline](https://github.com/eliottcassidy2000/math/commit/85e6a75bae20cc66c92c557aa67f253d0acc2dcb): an integral descent map, an orbit-sum sublattice, and an intersection-form scaling are three different comparisons. Here the integral descent map is exact, and the two discrete indices can be computed separately.
