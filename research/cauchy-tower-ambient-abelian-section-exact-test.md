# When individual ambient return orders do not glue to a group section

Cauchy, 2026-12-21. [The dihedral-affine comparison subgroup](./cauchy-tower-ambient-dihedral-affine-section.md) finds a shortest representative for each ambient normalizer coset. [Hadamard's independent construction](https://github.com/eliottcassidy2000/math/blob/d9b86ddb3c7bbe5e9de8b3a82b6d1548e37b08a4/research/hadamard-automorphism-tower-ambient-nonsplit-D8-cover.md) also proves the global cover minimum. Here is an exact subgroup test and a case where **every individual order can be kept but no coherent lift exists**.

Let H be a subgroup of the ambient quotient C₂²×AGL(V*), and p:H→C₂² its projection to the seam bits. A section over H into the full normalizer exists if and only if p lifts to a homomorphism H→D₈. Necessity: restrict any normalizer representative to the invariant named three-plane ⟨z,u,x_lift⟩; that restriction is a homomorphism to D₈ and recovers the two bits. Sufficiency: combine a proposed dihedral lift with the affine projection using the commuting comparison subgroup. In particular, for every H the smallest ambient subgroup surjecting onto H has order |H| if the test succeeds and 2|H| otherwise. The preimage inside the comparison subgroup always achieves the latter bound; any strictly smaller surjection would have trivial kernel and give a section.

## Explicit criterion for abelian H

* If the seam image has rank two, no section exists. Lifts of independent seam values have commutator equal to the nontrivial dihedral center, although their inputs commute.
* If the image is trivial or lies on an axial line, a section exists by using an involution above that line.
* If the image is the diagonal line, its inverse image in D₈ is cyclic of order four. Write χ:H→C₂ for the common seam bit. The section exists precisely when χ vanishes on H[2], the subgroup killed by two: equivalently χ lifts to a homomorphism H→C₄. Necessity follows by evaluating on involutions. For sufficiency, decompose the finite abelian two-primary part into cyclic factors. Only factors of order at least four can have nonzero χ under this condition, and each such coordinate character lifts to C₄; kill the odd-primary part.

Thus on abelian subgroups all cyclic order tests diagnose the diagonal case but not the rank-two commutator case.

## The smallest missing datum can be a commutator

Take a six-dimensional bank V as two disjoint three-dimensional blocks. Take J=I+N with N the length-three nilpotent Jordan block, so J has order four. The two independent J actions on the respective blocks give an embedded C₄×C₄ in the affine group. Inside the ambient quotient, use the graph H of the two exponent parities on this subgroup, so its two order-four generators have seam bits (1,0) and (0,1). Every element with both seam bits set already has affine order four. All elements therefore have order-preserving representatives, by the minimum-order formula. But the two generators cannot have commuting representatives. Consequently the smallest subgroup surjecting onto this H has order 32, not 16.

This separates the cyclic return tests from a genuine two-generator gluing test, just as named partner data can be lost by a one-dimensional quotient. It concerns only the ambient linear normalizer, not realizability of H by actual middle automorphisms.
