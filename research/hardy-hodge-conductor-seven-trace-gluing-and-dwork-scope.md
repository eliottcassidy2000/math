# The conductor-seven exceptional directions have an exact index-three trace seam

Eliott's [beyond-CM experiments](https://github.com/ContinuumCoder/Experiments-on-the-Hodge-conjecture-beyond-CM) and [Zheng's Dwork preprint](https://hexagonmath.org/pdf/2612.04681v1) give different algebraic sources for rational Hodge tensors. The first also supplies an exact, independently checkable arithmetic seam. It is a comparison with the archive's integral Prym and eight-plane work, not an integral Hodge theorem.

## From the algebraic cycles to a marked coefficient lattice

In [Mumford fourfolds, Example 4.1](https://github.com/ContinuumCoder/Experiments-on-the-Hodge-conjecture-beyond-CM/blob/af3c45b412d8794ee056e1d7e44840b984cf6308/papers/mumford-fourfolds.tex), the three conjugate projectors π_i act on separate rank-nine summands T_i in H². The cycle Z(μ) represents ∑_i σ_i(μ)π_i, where F=Q(ζ₇)^+. Adding a rational scalar to μ changes the equal-weight sum, which is already in the divisor-generated space. Hence the exceptional rational coefficient space is F/Q, with two independent directions. Since the π_i are mutually orthogonal idempotents of trace 9, the composition-trace pairing on this block is exactly 9 Tr_(F/Q)(μν), before forgetting the equal-weight line. The normalized trace form below divides that factor of nine out; it does not assert that the cycles are integral or that this metric is a cup-product polarization on all integral classes.

Take θ=ζ₇+ζ₇⁻¹, with θ³+θ²−2θ−1=0. The basis (1,θ,θ²) has trace matrix
```
[[3,-1,5],[-1,5,-4],[5,-4,13]],
```
of determinant 49. It is an integral basis, since the conductor-seven cubic field has discriminant 49 (also, reduction at 7 shifts its equation to the Eisenstein polynomial of θ−2: y³+7y²+14y+7, so the basis is maximal at the only possible index prime). The traces (3,−1,5) show that the trace map is onto Z. For O=Z[θ], write O⁰=ker Tr and pr(a)=a−Tr(a)/3. Then
```
O / (Z·1 ⊕ O⁰) ≅ Z/3,
Gram(O⁰) = 7 [[2,-1],[-1,2]],
Gram(pr(O)) = (7/3) [[2,-1],[-1,2]].
```
The first Gram is in the basis θ²−θ−2, θ²+2θ−1, the second in the basis pr(θ),pr(θ²). The inclusion O⁰→pr(O) has index three. The projected trace form is the orthogonal comparison for the quotient, not the form obtained by simply discarding the first coordinate of the nonsplit Gram.

**Two local marks:** all of this trace-line gluing is at 3, whereas the coefficient order has discriminant supported only at 7. Modulo 7 it is F₇[y]/(y³); a three-projector splitting over a rational splitting field does not turn that local coefficient algebra into three reduced factors. Conversely O⁰ has determinant 147 and discriminant group Z/7 ⊕ Z/21, with exactly one 3-slot. There is no integral Galois-equivariant projection O→O⁰: rationally the only Galois-equivariant projection is pr, and pr(θ) contains 1/3. In particular this obstruction persists over Z₍₃₎ and goes away after inverting 3.

## What transfers, and what doesn't

The [ordered-root Prym](https://github.com/eliottcassidy2000/math/blob/21830ebbcf50fa26360e96c8af4384d818cadcc9/research/hardy-riesel-ordered-root-jacobian-four-elliptic-factors.md) has the same A₂ shape and a marked 3-primary gluing, but those are a polarization on a pair of elliptic directions and an actual isogeny kernel. Here the shape measures the arithmetic of three conjugate **projector coefficients**. These are not isomorphic motives or integral pairings. In the [eight-plane sextic](https://github.com/eliottcassidy2000/math/blob/7862ae8891650d6e620676fafc9121f1f9156804/research/hodge-eight-planes-fermat-cross-pairing-three-saturation.md), the separate, explicit Fermat-plane test excludes a 3-saturation defect for the marked plane lattice; one may not infer either presence or absence of that defect from this coefficient model.

Zheng's Example 1.1 and §25 instead use elementary modifications of a bundle on a line and specialize the alternating correspondences. The stated quintic support is for the primitive rank-five **exterior square of a rank-four invariant piece**; the sextic's independent marked volume is the determinant of a **different, rank-five invariant piece**. The former is detected by codimension-one support, the latter by a tensor that changes sign under reflection although all pairing tensors do not. The two exceptional Mumford directions come from unequal weights on permuted rank-nine projectors, not from that determinant sign. Consequently the useful transfer to the eight-plane program is to test a named sector and its integral gluing separately. Neither manuscript by itself constructs a period transport to the archived eight-plane example or supplies the outstanding mod-25 residue lift there. Zheng's very-general product and specialized determinant claims remain scoped to the Dwork and indicated mirror families.
