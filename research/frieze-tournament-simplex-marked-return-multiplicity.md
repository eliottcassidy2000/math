# The frieze simplex: a marked face costs one return fiber per new vertex

The archive uses MC3 in two different ways: [rank-three Max-Cut and its tetrahedral calibration](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/research/marked_frieze_wedge_mc3_rational_gram_and_quantifier_transfer_20261215.md), and [the functional-digraph cycle semiring](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/research/mc3_eighth_wedge_frieze_completion_factoring_and_ph.md). The two readings are not interchangeable. The first supplies a geometric four-point frame; the second counts exactly how many integral lifts a marked frieze edge leaves per new vertex. This is a comparison of marked realizations, not an equivalence of optimization problems.

## A common four-point carrier

Orient the edges of a labelled simplex and assign antisymmetric labels Δ_ij. A rank-two frieze realization means actual columns v_i in a common two-row frame with Δ_ij=det(v_i,v_j). Its tetrahedral equation is
```
Δ_ij Δ_kl − Δ_ik Δ_jl + Δ_il Δ_jk = 0.
```
This is the Plücker/Ptolemy relation underlying the local frieze, with prescribed determinant labels; no positive integral Conway–Coxeter polygon is assumed. On unit pivot Δ_12, the tetrahedra containing edge 12 suffice: take v₁=(1,0), v₂=(0,Δ₁₂) and v_i=(−Δ₂ᵢ/Δ₁₂, Δ₁ᵢ). The check on a tetrahedron is therefore the check that the two ways of comparing the two new vertices are compatible with **one** marked frame.

Over F₃ a pure tournament has all Δ_ij=±1. Its frieze realization uses distinct projective directions, so has at most four vertices, and the four directions of P¹(F₃) attain that cap. A direct tournament explanation: switch individual signs to make one marked root a source. The Pfaffian at root plus three leaves is the signed cyclic triangle sum of the leaves. Its integer value is ±3 for a cyclic triple and ±1 for a transitive triple. Thus rank two over F₃ means every leaf triple is cyclic; this holds for a directed 3-cycle but not on four leaves (one vertex has two out-neighbors or two in-neighbors, making a transitive triple). On four labelled vertices there are exactly 2³·2=16 valid tournaments, from eight switchings and the two normalized cyclic directions. Over any other odd prime field the same tetrahedral sums never vanish, so no four-vertex pure-sign example exists.

The four projective directions can be labelled by the real MC₃ anchor tetrahedron (s,t,st)/√3. PGL₂(F₃) acts faithfully as all S₄ on the directions, since it has order 24 and only a scalar can fix every projective point. The determinant square class descends to PGL₂, is nontrivial, and therefore equals permutation parity. On the real tetrahedron the determinant of the orthogonal vertex permutation is the same parity (the tetrahedral representation is the permutation representation minus its fixed line). Hence the projective frieze determinant character and the rank-three oriented tetrahedron agree **on the marked labels**. Changing the representative of a projective direction is the vertex switch in the tournament. The MC₃ Gram matrix alone cannot distinguish the two oriented frames; no branch sign can be recovered from the cut optimum alone. This uses the archive's weighted tetrahedral calibration, not the assertion that an unweighted four-clique would enforce it; see the primary [rank-three product-state formulation](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ITCS.2025.63).

## Nonunit pivots: divide the whole edge form before reading tetrahedra

Over R=Z/p^e, let a<e be the minimum valuation of a nonzero edge label. Write B=Δ/p^a over Z/p^(e−a), canonically defined coordinatewise. Then the following are equivalent:
1. Δ has a common two-row determinant realization over R.
2. B does so over Z/p^(e−a).
3. The tetrahedra containing a unit pivot of B have zero Pfaffian over Z/p^(e−a).
4. The corresponding Pfaffians of **any** integer lift of Δ vanish modulo p^(e+a).

For 1→2, if u,v are the two rows, use an invertible change of ambient vertex coordinates to make u=p^b e₁. Subtract the e₁-component of v in the wedge and factor out the common p^c of its remaining coordinates. The edge valuation is then a=b+c<e and the normalized wedge is visibly decomposable. Reverse the coordinate change over the smaller ring. For 2→1 lift the two rows from the smaller ring and multiply one by p^a. The unit-pivot construction proves 2↔3, and the quadratic Pfaffian supplies 3↔4. A lift change adds a multiple of p^e paired with an entry divisible by p^a, so this precision test is intrinsic. The precision e+a is sharp: on four vertices use just Δ₁₂=p^a, Δ₃₄=p^(e−1) and antisymmetry, with a>0. Lower precision e+a−1 sees a zero Pfaffian, but normalization exposes the second independent block. Thus passing every raw tetrahedral equation modulo p^e need not give any two-row realization.

## The exact cycle-return multiplier per unobserved vertex

Take a compatible Δ with the above mark. Invertible vertex-coordinate changes put it in form p^a e₁∧e₂. For the canonical edge form fix any first two columns with det(v₁,v₂)=p^a. A remaining column must lie in the common determinant kernel K of these two columns. Smith reduction of the marked 2×2 pair has exponents b,c with b+c=a. Thus |K|=p^a: after changing coordinates one component is a multiple of p^(e−b), the other a multiple of p^(e−c), in either order. Any two members of K have determinant divisible by p^(2e−a), hence zero in R, so **all choices at new vertices are independent** and preserve every marked edge. There are p^(a(n−2)) completions with the first pair fixed. Conversely all possibilities lie in K by the two edge constraints, so none are missed. To use an arbitrary compatible boundary with the marked pivot, first apply the pivot-preserving elimination of the other two entries at each new vertex; in any case the claim above counts the canonical reduced fiber.

This is exactly the number of cycles of the marked additive return x↦x+p^a on Z/p^e, raised to the number of extra vertices. One can identify its p^a classes with a mixed-radix read of K after **choosing** the Smith coordinate frame; the agreement of counts does not produce a canonical orientation-free identification. A kernel separately at each p is combined by CRT, for nonzero local pivot at each component. For a free first pair the exact number of choices is
```
sum_(t=0)^a (p^(2(e−t)) − p^(2(e−t−1))) p^(e+t).
```
Indeed t is the first column's valuation; its determinant functional on the second column has image p^tR and p^(e+t) preimages of p^a. Multiply by the independent factor p^(a(n−2)) to count ordered marked full frames, not their gauge-orbits.

Exact finite audits: the pure-sign counts on 2,3,4,5,6 labelled vertices are 2,8,16,0,0. Exhaustive ordered pivot pairs over Z/8 and Z/9 give pair counts (384,576,672) and (648,864) as a increases, with zero exceptions to the kernel size and pairwise-zero determinant assertion.

**Relation to Mondrian.** A positive tiling, a calibrated Gram block, a cycle-system factor and a common frieze realization are four different notions. The bridge above identifies an exact multiplicity and an oriented four-point datum they can be asked to carry. It does not build an unmarked equal-area wire. A useful next test is to arrange two weighted seam modules whose shared boundary fixes the Smith pivot and to verify whether the observed completion multiplicity is the product of the two actual overlap fibers, rather than the product of their unmarked shapes.
