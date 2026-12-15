# The maximal order for simplicial deletion Frobenii

Extend the [three-node maximality calculation](https://github.com/eliottcassidy2000/math/blob/06ba76ad8943796779b7dd1378102f807b82f155/research/project-zeros-three-node-commuting-frobenius-lambda-structure.md) to the [simplicial face order](https://github.com/eliottcassidy2000/math/blob/6f44e94172e436d2b1dfec45404438d9cf50f1a8/research/project-zeros-scalar-commuting-frobenius-face-orders.md). Fix the rational Adams maps on functions of faces: (ψ_p f)(T)=f(T minus S_p), where S_p is the set of vertices whose integer label d_i is divisible by p. These maps commute. What is the largest integral suborder on which each really lifts Frobenius?

It is exactly the functions f from faces to Z satisfying
```
f(T) ≡ f(T minus S_p) mod p   for every p and every face T.
```
Call this order B. Necessity follows coordinatewise from ψ_p(f)≡f^p modulo p in any such order. Sufficiency needs a *second* congruence, because coordinatewise division by p need not stay in the order. For f∈B put g=(ψ_p f−f^p)/p. This has integer coordinates. At a different prime ℓ, the ℓ-test holds since p is a unit modulo ℓ, f satisfies the ℓ-test, and the deletion maps commute. At p, the two values of f being compared agree mod p, so their pth powers agree mod p² by the binomial theorem. The ψ_p part is constant along that entire fibre. Therefore g satisfies the p-test too. This proves g∈B and the maximality claim.

In the elementary face basis write h_U(T)=1 if U⊆T and zero otherwise, and f=∑ c_U h_U. The p-test says f≡ψ_p(f) mod p in the triangular, determinant-one face-incidence basis, so c_U must be divisible by p exactly when it is a constraint and U meets S_p. Thus:
```
B = direct sum over faces U of rad(∏_{i∈U} d_i) · Z h_U.
A_K = direct sum over faces U of (∏_{i∈U} d_i) · Z h_U.
```
The index [B:A_K] is the product over faces of the ratios of these displayed factors. Equality holds iff each vertex label is squarefree and no edge joins two vertices sharing a prime. For the two-vertex edge labeled (p,p), both singletons retain weight p but the mixed face changes weight from p² to p; the index is exactly p. For labels (2,3) every weight is already squarefree, with or without the mixed face. This pinpoints why the repeated-prime square and the distinct-prime square need different integral comparison lattices even though their rational face geometry is the same.

This keeps exactly the information required for the fixed commuting deletion maps. It does not identify B with any projective shtuka model or the Lean endpoint field.
