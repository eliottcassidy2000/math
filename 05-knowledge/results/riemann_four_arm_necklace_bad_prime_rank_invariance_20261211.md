# Four-arm factor reversals preserve every sandpile generator count

The [factor-reversal Smith comparison](https://github.com/eliottcassidy2000/math/blob/ff87089c14f360ab9421e21a579c5b0cc5c8a617/05-knowledge/results/honeycomb_factor_reversal_tree_alias_smith_rank_split_20261211.md) found that eight arms can split the prime-rank readout, and that the four-arm product aliases have equal full local Smith lists at tame primes. For four arms, **the generator count remains equal at every prime**, including primes dividing the period or any chain length. Here the primes dividing lengths have an explicit contracted-graph formula. This does not assert that their higher Smith layers always agree.

Use shifts (0,e,f,e+f) and lengths (ar,br,as,bs), with the reversal (as,bs,ar,br). Assume gcd(n,e,f)=1 for the period n, so the graph is connected. Let κ_p be the dimension of the critical group modulo p.

## If some path lengths vanish modulo p

Let Z be the skeleton subgraph containing just the arms of zero length modulo p, retaining all cubic-part junctions and parallel incidences. In the mod-p Laplacian kernel, harmonicity at the interior sites of a subdivided path makes the current constant; terminal potential difference equals length times current. Hence potentials are constant on the components of Z. Every other arm has current equal to potential difference divided by its length. Sum current conservation over a component of Z: the resulting equation is precisely the weighted Laplacian on the contracted graph, whose conductances are the reciprocals of the surviving unit lengths. Conversely whenever these component equations hold, solve the vertex divergences on Z by a spanning forest, leaving an arbitrary cycle-space current of dimension β₁(Z). This works over every F_p, including F₂. The map from physical vertex potentials to junction potentials and path currents is an exact kernel identification. Therefore

    κ_p = β₁(Z) + nullity(contracted weighted Laplacian) − 1.

There cannot be exactly one zero-length arm, since the lengths are a product table. For three zero arms, Z is connected: the differences of any three corners of the shift rectangle generate e,f, so its rank contribution is n+1. For four zero arms, Z is connected and the result is 2n+1. For exactly two zero arms, they form a row or column of the product table, with shift difference h in {e,f}. Let g=gcd(n,h), t=n/g. Then Z has g components, each a cycle counting parallel edges, and β₁(Z)=g. The two remaining arms project to the same oriented offset on the g components (up to the common choice of orientation), the other shift direction, which generates the quotient. Their total effective conductance is

    γ = t(1/ℓ₁+1/ℓ₂) mod p,

where ℓ₁,ℓ₂ are the two unit lengths. Thus the contracted nullity is g if γ=0; otherwise it is min(2,p^v_p(g)), the nullity of the symbol (1−z)² times a unit on F_p[z]/(z^g−1). In particular the calculation includes g=1 and wild lengths. Reversal preserves the zero-arm line direction, or moves it to the parallel opposite line. This preserves g and the two unit lengths, hence the whole formula.

## If all four lengths are units

Work directly in the group algebra, with P=AB for unit-coefficient binomials A,B and involution z↦z⁻¹. If W=P(1) is nonzero mod p, eliminate a diagonal block: the remaining operator depends only on W²−PP*, which is unchanged. This gives equality of the **whole p-primary Smith list** in this subcase, even if p|n, by doing the same elimination over Z_p.

If W=0 mod p, the two off-diagonal blocks determine the rank separately. Their nullities are the degrees of gcd(P,z^n−1) and gcd(P*,z^n−1), which are equal by inversion. This formulation keeps multiplicities even when p|n. At least one factor vanishes at z=1, and the divisor of its roots with multiplicities is invariant under inversion: it is a scalar multiple of 1−z^h modulo p. Reverse that factor and its root divisor is unchanged; reverse the other one and inversion of the entire root multiset gives the same gcd degree. Hence the generator count again agrees. This also covers lengths and exponents with symmetries; no assumption that the reduction is squarefree is used.

The eight-arm rank-splitting construction shows that the product assumption of just two binomials is significant. Under the additional assumption that all lengths are units and at least one binomial is a unit in Z_p[z]/(z^n−1), the relevant reversals even give equivalent full blocks by a diagonal unit conjugation: if the reversed factor B is a unit, use B*/B (with the monomial normalization for reversal); if A is a unit, first exchange sheets and then use A/A*. For the remaining bad-prime cases this note establishes only the first Smith layer.

Independent checks used the grounded literal current-potential matrix and mod-p elimination on 2,483 connected cases, including 1,570 bad-length and 579 bad-period cases (the two classes overlap). No root-of-unity decomposition was used in the validation.
