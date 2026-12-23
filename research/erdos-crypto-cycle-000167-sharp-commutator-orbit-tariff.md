# Cycle session 11/223 — 000167: sharp simultaneous commutator-orbit tariff

Start 157, current 167, next 168. [Source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000167-choiceless-cannot-solve-equations). Read README, group law in systems, full orbits lemma and plane argument, and final theorem proof. We strengthen the source's face-obstacle/orbit inequality by a factor of two, using a common symplectic frame in place of two separate stabilizer estimates.

The source's group is G=C₂×C₂×Z₁ with multiplication
 (a,b,φ)(a',b',φ')=(a+a', b+b', φ+φ'+∂(a b')),
where ab' is componentwise product on faces and Z₁ is the cycle subspace. Let x be any point of a G-set and S its stabilizer; let K=S∩Z₁ (identify central translations with Z₁), d=dim(Z₁/K), N=dim C₂ (the number of faces), and M={f:∂f∉K}, the actual set of faces whose translations move x.

**Theorem.** log_p |Gx| ≥ |M|+d. In particular |M|≤log_p|Gx|, twice as strong as the source's 2 log_p bound. For every specified central intersection K, equality is achievable on a coset G-set.

Proof. Projection of S to C₂⊕C₂ is an additive subgroup P, hence an F_p-subspace, and |G:S|=p^(2N−dim P+d). In the quotient Z₁/K the commutator must vanish for every pair of elements of S. Choose a **single common** linear functional λ: (Z₁/K)⊗F_p(t₁,…,t_d)→F_p(t₁,…,t_d) assigning independent indeterminates to a basis. Then λ(∂f) vanishes exactly for f∉M. The alternating form on the extended 2N-dimensional projection space is
 B((a,b),(a',b'))=Σ_f λ(∂f)(a_f b'_f−a'_f b_f).
It has rank exactly 2|M| as a direct sum of two-dimensional blocks with common nonzero scalar weights, plus radical dimension 2(N−|M|). The extended P is totally isotropic because the commutator was in K before applying λ. Thus dim P≤2N−|M|, by passing to the nondegenerate polar quotient. This gives the bound in any characteristic including 2; no assumption of independence of face boundaries is needed. The use of a generic functional is essential: a single F_p-valued functional need not detect all moved faces simultaneously.

Sharpness: set S_K={(a,b,φ): b_f=0 for all f∈M, φ∈K}. This is a subgroup since ∂(a b') lies in K for all such tuples. It projects onto a space of dimension 2N−|M|, with central intersection K. The action of G on its left cosets has a point with this stabilizer and equality. This is sharp in the abstract G-set setting; it does not assert that every such stabilizer occurs among objects of every particular CPT run. At p=2, N=3 and d=1 with all three face boundaries having the same nonzero quotient value, the exact minimum orbit size is 16 (three nondegenerate pairs plus one central bit), while the source's generic bound only forces ≥4.

## Consequence for the source theorem
In its final grid-family proof, the variable called d there is the program-dependent size exponent from the used-set lemma; call it d_prog to avoid collision with the central index above. That proof chooses ε=1/(4 d_prog k) because it bounds moved faces by twice log_p orbit size and then requires |M(x)|≤m/(2k). Replace just the orbit inequality: one may now take ε=1/(2 d_prog k). Every later plane-disjointness, transfer and run-comparison inequality is unchanged. Thus the **exponent constant in the source's exponential-cube-root used-set bound can be doubled** by the sharper group calculation; this is a paper-level consequence, no Lean rebuild and no improved exponent of N itself. The construction is not an unconditional P vs NP or logic-for-P solution.

Three distinct prior directions:
- [October marked Heisenberg/Petersen selectors](https://github.com/eliottcassidy2000/math/commit/5447ae726c3a1d441136a3db43240989a6051857): retaining the actual commutator/face mark rather than forgetting its origin.
- [June cut/cycle symplectic audit](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207): a dot-product cut/cycle decomposition is not automatically Lagrangian; the present form is explicitly alternating with rank twice the support.
- [Exact central series for arbitrary abelian shear modules](https://github.com/eliottcassidy2000/math/commit/1121ebee351a50a4db09cf9ff02383faafbf9e8f): central intersection and projected image are different coordinates and cannot be collapsed into a single orbit count without losing information.

Hardy's thick-octahedral local-rank cost and finite-quotient blindness similarly distinguish central/deck constraints from raw carrier size; the present group has finite actions and an exact commutator obstruction instead. This sharpening is entirely elementary symplectic linear algebra.
