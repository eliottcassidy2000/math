# Exact diameter two of the derangement face of the Birkhoff polytope

Second pass on [note 219 polyhedron diameter](https://github.com/anthropics/crypto-notes/tree/main/notes/000219-polyhedron-diameter-bound), restricted to zero-diagonal doubly stochastic matrices. The vertices are derangement permutation matrices. Two are adjacent iff the relative permutation has exactly one nontrivial cycle: their union is a disjoint union of alternating even cycles, and its matching face is a cube of dimension equal to the nontrivial-cycle count.

The graph diameter is exactly 2 for n≥4 (and 1 at n=3). Moreover there is a direct two-step cycle-merging construction preserving the zero-diagonal constraints, with only one exceptional local four-point case.

Proof. Take derangements σ,τ, and put π=σ⁻¹τ. If π has at most one nontrivial cycle, they coincide or are adjacent. Otherwise let its nontrivial cycles have disjoint vertex sets B_1,...,B_k, k≥2. Choose one representative a_i∈B_i; use χ=(a_1 ... a_k). The permutation χ⁻¹π is one nontrivial cycle on the union of the B_i: follow each old cycle until the next chosen vertex, then jump to the preceding chosen cycle. Thus σ and σχ are adjacent, and so are σχ and τ, provided σχ is again a derangement. Precisely this needs σ(a_(i+1))≠a_i for all i cyclically.

For k≥3 choose any cyclic ordering of the blocks. If a vertex a in some B_i has no σ-preimage in the next block, fix a_i=a and choose other representatives backward around the cycle; with a next representative fixed, at most one value of its predecessor is forbidden, and every block has size≥2. The closing constraint is automatically satisfied by the chosen a. Otherwise σ⁻¹ maps every B_i into B_(i+1); chaining cardinalities around the cycle forces equality, so σ maps each block exactly to its predecessor. Reverse the cyclic ordering; because k≥3 the new predecessor and successor are different blocks, hence any representatives now satisfy every constraint.

For k=2, need a∈B_1,b∈B_2 with neither σ(a)=b nor σ(b)=a. At most |B_1|+|B_2| pairs are forbidden. Their product exceeds that sum unless both blocks have size 2, so a valid choice exists except possibly the 2+2 case. If both size2 and all four pairs forbidden, the four vertices must be preserved by σ and form an alternating directed 4-cycle (each potential forbidden pair must be accounted for by a distinct arc). Relabel within blocks so π=(1 2)(3 4), σ=(1 3 2 4). Choose instead χ=(1 3 2). Then σχ has no fixed point, χ is a single cycle, and χ⁻¹π=(1 3 4) is also one cycle; all other coordinates are unchanged. This completes the bound.

Sharpness at n=4: σ=(1 3)(2 4), τ=(1 4)(2 3) have two relative cycles. At n=5, in one-line notation σ=[3,4,5,1,2], τ=[4,3,1,5,2] have the same property. For n≥6 extend the n=4 example on the rest by a shared derangement. Hence the diameter cannot be one.

Verification: all 35963 unordered pairs of derangements for n=3,4,5,6 (2,9,44,265 vertices respectively) checked against exact cycle adjacency; no pair exceeds distance two.

Three roots:
- [Odd-cycle folded divisor dictionary](https://github.com/eliottcassidy2000/math/commit/2deeb61d59c9b5924b7855ba961948a3087d94da) isolates genuine cycles rather than aggregate dimensions.
- [Signed first-crossing chain law](https://github.com/eliottcassidy2000/math/commit/67af2ba8da26f47e35d5ede5372230905e89c77c) shows why preserving a marked constraint at every intermediate state matters.
- [Physical polynomial sheet incidence gluing](https://github.com/eliottcassidy2000/abstract-structures/commit/f7cd81d23f4c8cea51a8d36296d9b66689d9962a) similarly needs named edge slots, not just a rank count.
- [Hardy theta-block hypersimplices](https://github.com/eliottcassidy2000/math/commit/2bc59bbc174a536810e30a52807d3bcea2efccc7) have explicit local cycle-move geometry; the derangement face supplies a distinct exactly bounded diameter in which cycles can be merged.

No claim about arbitrary transportation faces, tournament score fibers, or the general polyhedron diameter bound.
