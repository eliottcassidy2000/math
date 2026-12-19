# The finite relation module of higher-order pullback gluing

[Euler's two-bank common register](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e92db9223476518d3c80c97e10da4ef3b65f1866/research/euler-heterogeneous-pullback-common-information-module.md) describes gluing through a lattice intersection. In three banks, pairwise common registers can all be zero and yet an arbitrary finite module of joint compatibility constraints can remain. The extra module has a direct intersection/sum formula; higher arities admit independently prescribed modules for every marked subset.

## Dual relations, not just ranks

Let O be a DVR with fraction field F. Fix a source X=O^n and finitely many congruence banks with finite-index kernels K_i at their own named deadlines. Let D_i=K_i^∨/X^∨, a finite submodule of F^n/O^n in the common frame, where lattice duality uses integral pairing. Finite duality is written (−)^* = Hom_O(−,F/O). The individual attainable report module is D_i^*. For a marked set T put

    R_T = ker(⊕_{i∈T} D_i → Σ_{i∈T} D_i),

with the arrow coordinate addition. Dualize this presentation: the quotient of the direct product of attainable individual reports by the jointly attainable tuples is R_T^*. Concretely a tuple glues iff its evaluation against every relation in R_T vanishes. Uniformity on the joint image follows because every compatible tuple has an equal-size fiber modulo the joint kernel.

Let P_T be the sum in R_T of all proper restriction modules R_U, embedded by extension by zero. Then

    new_T = R_T / P_T

is the exact obstruction missed by testing every proper subbank. Indeed the proper tests place the tuple in the annihilator of P_T, and full gluing cuts it further by new_T^*. If one chooses uniformly among tuples passing all proper tests, the exact fraction that glue is q^(−length(new_T)), where q is the residue size. No assertion of unconditional independence of overlapping reports is involved.

## Three banks: a sum/intersection quotient

For T={1,2,3}, projection of R_T to coordinate 3 has image D_3∩(D_1+D_2) and kernel R_{12}. The images of R_{13} and R_{23} are respectively D_3∩D_1 and D_3∩D_2. Thus

    new_{123} ≅ [D_3 ∩ (D_1+D_2)] / [(D_3∩D_1)+(D_3∩D_2)].

The left side also makes its symmetry under permuting the three labels clear. Test fixture: in M⊕M, take the two coordinate copies of a finite O-module M and its diagonal. Every pair has zero common register, but the triple carries M as its new obstruction. For M=O/π² and M=(O/π)² one sees the same 2-digit length but different gluing registers.

## Realize every marked higher-order obstruction simultaneously

Prescribe any finite O-module M_S for every named subset S of a finite roster with |S|≥2, with zero modules permitted. Independently allocate a block M_S^(|S|−1). For the first |S|−1 members of S use the coordinate copies; for the last use the diagonal. Members outside S have zero component there. Take their direct sums across all blocks for each D_i.

On the S block no proper subset of the selected copies has a relation: a missing coordinate copy first forces the diagonal argument to vanish, or if the diagonal is absent the coordinate copies are independent. The full block has a relation module isomorphic to M_S. Therefore, preserving all inclusion maps,

    R_T ≅ ⊕_{S⊆T} M_S,       new_T ≅ M_T.

These are actual ordinary-DVR pullback banks: embed the finite ambient block sum in F^n/O^n by elementary divisors, choose generators for each D_i, and clear the denominator of each as its own deadline. All evaluations then use the same marked source lattice. As in [the rank constraint for a fixed row bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/571671557eb775676d2bb36e7037cf137d84f4d1/research/hadamard-pullback-one-basis-for-deadline-ray.md), this construction pays for extra independent directions in the source. It is not a fixed-rank free gain or a global arithmetic descent principle. General banks need not split as independent blocks; the quotient definition does not require a split.
