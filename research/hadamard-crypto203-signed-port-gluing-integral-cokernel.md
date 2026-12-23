# Codimension-one local stars: exact integral port-gluing and Smith determinants

2026-12-23. Rotation 203, independent lattice graph geometry from the source overview's local star constraints. This does not construct a Tanner code, improve a cryptographic primitive, or prove a coding theorem.

Let G be a finite loopless graph, and H=Z^(half-edges). Each vertex v has one primitive local relation sum_{e∋v} c_{ve} x_{ve}=0 with all incidence weights nonzero integers and gcd1 at v. Let U⊂H be the direct sum of these local kernels. The global comparison map C:U→Z^E sends local half-edge values to their endpoint differences, so ker C is the compatible assignments.

**Exact quotient theorem.** Coker C is naturally Z^V / Q Z^E, where column e=vw of Q has precisely c_{ve},c_{we} in the corresponding vertex rows. Proof: let Δ⊂H consist of equal endpoint pairs (one free variable per edge). The endpoint difference map identifies H/Δ with Z^E. Coker C=H/(U+Δ). The local relation map H→Z^V is surjective by primitivity and has kernel U. It takes Δ to the column image Q. This proves the claimed integral quotient in the original physical coordinates; no rational rank calculation substitutes for it.

## Universal signed-star case
If c_{ve}=±1, clear one spanning tree per connected component. Each tree relation identifies its two vertex generators up to sign. The remaining edges then contribute either 0 or ±2 times the one surviving generator. Define a component balanced iff every cycle product of gains -c_{ve}/c_{we} is +1. Its cokernel contribution is exactly Z if balanced, Z/2 otherwise. Thus Coker C is the direct sum of one such contribution per component. No higher torsion survives in this case; the two-torsion is a genuine integer gluing defect seen as one extra kernel direction modulo2.

For k connected components and b balanced, total domain rank 2|E|-|V|, hence field dimension of compatible assignments is |E|-|V|+b in odd characteristic or Q, and |E|-|V|+k in characteristic2. For a connected cubic graph, this is |V|/2+1 when balanced, |V|/2 otherwise, but always |V|/2+1 over F2. In particular rooted K4 has dimension2 or3 over odd fields and3 over F2; cube has4 or5 versus5. Balanced sign choices, when each edge ratio is independently specified, count 2^(|V|-k) of 2^|E|, because one vertex sign potential per component is redundant. All 64 K4 and 4096 cube sign choices verified by modular elimination, with precisely8 and128 balanced.

## Arbitrary integral weights: exact minor recipe
The quotient formula also gives every Smith determinantal divisor by a graph formula. Select equal-size sets of retained vertex rows and edge columns of Q. Form the graph of chosen edges on all vertices, with deleted rows marked as roots. A square minor can be nonzero only if every connected selected-edge component has equal edge count and retained row count, since separate blocks share no coordinates. For a connected component with v vertices and e edges, e>=v-1:
- If e=v-1, it is a tree with exactly one deleted row. Its determinant up to sign is the product of the weights at all child endpoints, rooting the chosen tree at the deleted row. This includes isolated omitted vertices, contributing1.
- If e=v, it is a unicyclic component with no deleted row. Peel its attached trees by expansion at leaf rows; then the determinant is the product of leaf factors times the two possible cyclic assignments. With cycle vertices v_i and edges e_i=v_i v_(i+1), one product is prod c_(v_i,e_i), the other prod c_(v_(i+1),e_i), combined with relative sign (-1)^(cycle length-1).
- No component with >v edges can occur in a nonsingular square minor.
These rules follow directly from expanding leaf rows and noting there are exactly two perfect row-to-column selections in a simple cycle. A determinant vanishes if any of the remaining cycle sums cancels.

Taking gcd over all such rooted-forest/unicycle products at each order gives exactly the Smith determinantal divisors of Q, hence the torsion part of Coker C, including arbitrary prime-power weights. This separates a spanning-tree clearing of named ports from the extra gluing terms around actual cycles. A pooled determinant or lcm of row weights alone is not generally enough.

## Roots
- Prior four-block sheet-ring exact linear gluing: https://github.com/eliottcassidy2000/math/commit/3aaeda539962bc222991090f60147976329775cc — one local port is retained as a genuine integral quotient; here a signed cycle determines its torsion.
- Prior marked triangle signed incidence holonomy: https://github.com/eliottcassidy2000/math/commit/2b3fc70a3fbdb8a3eac0a7138938e69766a1c75f — same distinction between a tree and a closed loop, now over integer half-edges.
- Shannon's original 2-and-3 windings vs actual edge basis idea, extended by degree-budget work: https://github.com/eliottcassidy2000/math/commit/31f9670d528551b78f32d7f692abef08ae58533f — cycle gains here determine weighted incidence Smith factors, not an arbitrary replacement basis.
- Prior fixed-shift integral row-clock: https://github.com/eliottcassidy2000/math/commit/20a32f020bf760a0b559375e414c44c7d35f4352 — integral clearing preserves actual coordinates and requires no denominator in the unit-weight case.

This is an exact comparison-lattice model for codimension-one local relations. It does not imply a global arithmetic shtuka, graph expansion, or a coding statement.
