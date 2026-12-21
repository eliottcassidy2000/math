# Optimal sparse generator seams for the Recamán normalizer clocks

The [finite uncolored reset](euler-recaman-finite-uncolored-normalizer-tournament.md) stores every coset edge. The [coordinatewise sparse reset](hadamard-recaman-normalizer-finitary-coset-lanes.md) makes each interface finite degree but still stores an entire coordinate coset. On each clock factor one can instead store a **minimum-size conjugation-invariant generating set**. The same theorem gives exact edit costs for a nested family of these minimum interfaces.

For j≥2 let A=Z/3ʲ, b act by multiplication by 4 with order 3ʲ⁻¹, K=A⋊⟨b⟩, and Hₖ=3^(j−k)A⋊⟨b⟩ for 0≤k≤j. Recall N_K(Hₖ)=H_(k+1) for k<j. Write pairs as (a,bᵗ). Define
```
Sₖ = {(a,b): a ∈ 3^(j−k)A}               for k<j;
Sⱼ = S_(j−1) ∪ {(4^m,1): 0≤m<3^(j−1)}.
```
Each Sₖ generates Hₖ. For k<j it contains (0,b), and differences against (0,b) give every element of the translation subgroup. At the last stage it adds a horizontal generator 1.

For k<j the set is invariant under N_K(Hₖ): conjugation preserves the b-exponent, and a normalizer preserves Hₖ. At k=j the old set S_(j−1) is invariant under all of K since H_(j−1) is normal; the added horizontal elements form one full conjugacy orbit. Conversely any conjugator preserving Sₖ preserves the subgroup it generates, so the setwise conjugation stabilizer is exactly N_K(Hₖ).

## Sharpness in the invariant generating-set model

For k<j any generating set contains an element (a,bᵗ) with t a unit modulo 3, by projection to ⟨b⟩. Conjugation by translations from H_(k+1) adds (1−4ᵗ)3^(j−k−1)A to its translation entry. Since v₃(1−4ᵗ)=1, this orbit has size 3ᵏ. Thus every N_K(Hₖ)-invariant generating set has at least 3ᵏ elements, and Sₖ meets the bound.

For k=j use the surjection K→F₃² sending (a,bᵗ) to (a mod 3,t mod 3). Any generating set must contain elements in two different nonzero projective directions of this quotient. A full conjugacy orbit stays in one vector fiber. If t mod 3 is nonzero, the horizontal conjugations give 3^(j−1) distinct elements. If a mod 3 is nonzero, conjugation by b already gives 3^(j−1) distinct elements, regardless of t. Therefore the invariant generating set needs at least 2·3^(j−1) elements, and Sⱼ meets the bound. The j=1 factor is abelian C₃: use the empty set at H₀=1 and one generator at H₁=C₃.

## Exact tournament rewrite

On two synchronized copies of the ambient regular action, reverse (x,y) precisely for yx⁻¹∈Sₖ, with coordinate j embedded in the ambient. Conjugation of this difference is the only effect of a left translation. The set is finite, so both the [intrinsic twin-anchor reconstruction](weil-uncolored-tournament-relative-normalizers.md) and the intrinsic finite-disagreement lanes continue to work. For finite ambient order N, a seam has N|Sₖ| reversed arcs. The number added by a single reset is 2N·3ᵏ for k<j−1, and N·3^(j−1) at the final step. No old arc is changed back. The previous complete-coset seam needed 3^(j−1) times as many stored arcs at each proper stage, and at the final reset the cost was 2N·3^(2j−2).

The whole coset relation is still recoverable: take the undirected equivalence closure of the received edges on the common named coordinates. Thus this is an exact generator compression, in the same sense that a Recamán landing packet stores enough named information to replay the omitted moves. The proved minima concern invariant sets required to generate the intended subgroup; a different encoding required only to reproduce the same stabilizer could be cheaper. The reset remains external and this does not solve the ordinary finite-seed Aut question.
