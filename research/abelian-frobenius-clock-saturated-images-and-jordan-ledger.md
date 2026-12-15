# Abelian Frobenius clock images are saturated at every rung

Use the [maximal abelian character-path order](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f3f77e3d981a2a6bf350ce979349d78f48abf6fa/sources/abelian-clocks-maximal-frobenius-order-cyclic-character-paths.md). Fix p and first take G a p-group. Write M for its maximal Frobenius-compatible Z_p-order inside A=Q_p[G], and ψ for the named p-map. For every s≥0,
```
ψ^s(M) = M ∩ ψ^s(A).
```
In particular reduction modulo p does not lose rank: the image of ψ^s on M/pM has dimension |p^sG|. This statement concerns the integral image lattice, not just an equality of rational dimensions.

Consider the ancestor-closed part of the character forest obtained as χ↦χ^(p^s), and project an element of A to that subtree; ψ^s is exactly pullback from these coordinates with field inclusions. The path-defined order on the subtree is the full projection of M, because one may extend a compatible tuple by attaching unassigned children one at a time: the cyclic path order surjects onto the shorter parent path. Pullback of this subtree order is inside M by Frobenius stability, using this extension. Conversely any rational pullback lying in M must be integral in the subtree order. To test a node of the subtree at depth j choose a preimage node at depth j+s, except that for the root use its own integral coordinate. On this cyclic path the pullback from the j-path to the (j+s)-path is exactly substitution T↦T^(p^s). The cyclic order has basis 1,T,…,T^(p^(j+s)−1); substitution sends the shorter cyclic basis into a literal subset of that integral basis. Thus a rational element of the shorter path is integral iff its pullback is integral. This proves saturation. For general G, its prime-to-p part gives the unramified coefficient factors of the existing theorem. Those factors undergo their invertible coefficient Frobenius; appending this automorphism does not alter saturation or ranks.

Consequently the marked reduction retains a complete nilpotent length ledger invisible to the normalization index. If G_p=⊕_i C_(p^λ_i), its image ranks are
```
R_s = |G|/|G_p| · p^[Σ_i max(λ_i−s,0)].
```
Thus the sequence log_p(R_(s−1)/R_s) recovers the number of cyclic factors of size at least p^s. Equivalently the transient Jordan blocks of the F_p-linear Frobenius have exact length-s multiplicities R_(s−1)−2R_s+R_(s+1); the stable invertible part is separate. For C63 at p=3 the ranks 63,21,7 give 28 blocks of length one and 14 of length two; for C7×C3×C3 they give 56 of length one and no longer ones. Both normalization indices agree, but this distinction already survives in the marked special fiber. The argument is a finite clock statement, not a construction of global shtukas.
