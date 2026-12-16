# A zero-carry even shore has an Eulerian negative-sign graph

In the balanced marked Moore-57 setting, take a nonspanning bipartite mixed component with an **even** shore U. If its second carry vanishes, the negative clean signs within U, viewed as edges of an ordinary graph, give **even degree at every vertex** after normalizing one row to all plus. Thus a four-vertex even shore with zero carry has only sign masks **0 and 7**, for *any* opposite shore size. This is a sign restriction, not an exclusion of all such components.

Use the block notation and [exterior elimination identity](https://github.com/eliottcassidy2000/math/blob/43b2e6b3264a0a3cccea2ed6555cf42bae0a5ca9/research/littlewood-moore57-four-by-nine-four-static-gram-entries.md). With W_left=B_left B_leftᵀ,
`[S, YYᵀ+49 W_left]=0.`
Modulo 4 the matrix inside the bracket is the Gram of the juxtaposed rows H=(Y | B_left), since 49≡1. In zero carry all entries in H are odd: the cross numerators are odd even at clean positions, and the exterior entries are clean signs. Put a=|U| and n=57−a. If t_i is the sum of the entries of row (H−1)/2, then modulo four the Gram is
`n·11ᵀ + 2(t1ᵀ+1tᵀ).`
Write S=11ᵀ−I−2N where N is the zero-diagonal adjacency matrix of the negative signs. The commutator of the all-ones matrix with the second term is divisible by four because a is even. The remaining term reduces to −2n[N,11ᵀ] modulo four. As n is odd, N1 is constant modulo two. Normalizing one row to all plus gives one vertex of degree zero, so the constant is zero. For four vertices, the remaining three can only carry the empty graph or the entire negative triangle.

## Nonzero carry on the same shore

This gives a shorter derivation of the [existing nonzero four-shore sign cut](https://github.com/eliottcassidy2000/math/blob/3b4654c6f71a02faf4f1b8622ec3cfc194255eb7/research/moore57-four-shore-carry-spectral-and-rectangle-veto.md) and an even-shore generalization. Let d indicate the **inactive** vertices in U. The cross entries on those rows are odd, and the active universal rows are even. The opposite shore b is odd and the number m=57−a−b of clean outside columns is even. Both a and the active-set size are even, so |d| is even. Write Y=d1ᵀ+2V and B_left=11ᵀ+2R modulo four, and let z=V1. The Gram modulo four is
`b ddᵀ + 2(dzᵀ+zdᵀ) + m11ᵀ + 2(s1ᵀ+1sᵀ)`,
where s=R1. Dividing the commutator by 2 and reducing modulo 2 leaves
`(Nd + c·1) dᵀ + d(Nd + c·1)ᵀ = 0,   c=|d|/2 + sum(z) mod 2.`
Here the terms involving s vanish since a is even, and the term from [N,m11ᵀ] vanishes since m is even. Since d is nonzero at the named distance-four pair, this forces **Nd∈span(1,d)** over F₂. In the four-vertex case d=(1,1,0,0); after normalization, the two universal vertices must have equal parity of negative signs into the distance-four pair. The surviving masks are 0,3,4,7, as before.

This is an integer-to-binary filter: the same clean outside rows are used in both terms of the Gram. It does not treat a signed residue rectangle as independent of its exterior. Both restrictions can be applied before enumerating the opposite sign matrix.
