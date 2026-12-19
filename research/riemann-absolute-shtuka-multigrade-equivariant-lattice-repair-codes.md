# The equal repair index stops at two marked grades

For a [single marked subspace](https://github.com/eliottcassidy2000/math/blob/86c20213f031be065bc4e8c2a576d3f5016207e7/research/erdos-absolute-shtuka-linear-transport-repair-index.md), least equivariant split sublattice and overlattice indices agree. With a filtration of **three or more grades**, they can differ even when the invariant rational splitting is unique. A finite code measures the exact failure.

Fix a lattice Λ and an invariant rational direct sum V=⊕V_i adapted to the filtration. Define
```
L_i⁻=Λ∩V_i,      L_i⁺=pr_i(Λ),      G_i=L_i⁺/L_i⁻.
```
The largest split sublattice in Λ and smallest split overlattice over Λ are ⊕L_i⁻ and ⊕L_i⁺. They are equivariant under every named transport that preserves the summands and Λ. The quotient C=Λ/(⊕L_i⁻) is a subgroup of ⊕G_i, projects onto each G_i, and contains no nonzero vector supported on a single grade. The latter assertion follows by subtracting representatives of the other, integral coordinates from any lift of such a class. Conversely any subgroup C with those two properties realizes this situation, by taking its inverse image in ⊕L_i⁺.

Consequently the two indices, in the order shrink/enlarge, are exactly
```
|C|,           (∏|G_i|)/|C|.
```
In two grades the subgroup is the graph of an isomorphism, so they coincide. In m grades let M=max_i|G_i| and P=∏|G_i|. Both indices lie in [M,P/M]: use the surjective projections and injectivity after projecting away any single grade. If the rational splitting is unique these are the optimal equivariant indices, without minimizing over alternative complements.

## Sharp examples at every prime, with unique rational grading

For any prime p, m≥2 and 1≤k≤m−1, use rational two-dimensional grades V_i. Take integral bases e_i,f_i. Start from Γ=⊕(Z e_i+Z f_i). Add p-denominator vectors in the e_i coordinates according to the code
```
C = { (t₁,...,t_k,s,...,s) : s=t₁+...+t_k, t_i∈F_p } ⊂ F_p^m .
```
This linear code has dimension k, surjects on each coordinate and has no nonzero vector supported on one coordinate. Consequently Γ is exactly the sum of the intersections with the grades; each projection contributes one p-denominator direction.

On grade i use the unimodular transport with matrix
```
[[1+p²,p],[p,1]],
```
and let it be the identity on every other grade. It is identity modulo p, so preserves the glued lattice and its inverse does too. Its difference from the identity is invertible on grade i over Q. In fact a polynomial in this transport is the projection onto V_i: with f the degree-two characteristic polynomial on V_i, use I−f(T_i)/f(1). Thus any common invariant rational subspace is a direct sum of its intersections with the individual grades. The prefix flag ⊕_(i≤j)V_i therefore has only one invariant adapted splitting.

The exact shrinking and enlarging prices are **p^k and p^(m−k)**. For three grades one can have (p,p²) or (p²,p) while the three projected groups G_i all remain identical. The read that changes is the dimension of the coupling code, not the local denominator of any single grade. This concerns invariant lattice flags with linear transports, not the construction of arithmetic Frobenius.
