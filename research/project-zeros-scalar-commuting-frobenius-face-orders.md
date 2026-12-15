# A coherent prime-indexed Frobenius family on the three-node scalar order

The [single-map obstruction](https://github.com/eliottcassidy2000/math/blob/e92877310492a454154f1ecb152e2a8a7e54d2ef/research/project-zeros-three-node-scalar-no-joint-frobenius-lift.md) is real, but it is weaker than an obstruction to a *commuting family*. The two unique integral lifts it computes actually commute. The [integral jet model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3a4210b1cabea32de6f3b4f2adbd7e6fa4943ea4/sources/hadamard-project-zeros-three-node-integral-jet-20261215.md) shows the right generators.

In A=Z[t]/(t(t−2)(t−3)), put x=3t−t², y=t²−2t, so t=x+y. In the three labeled coordinates x=(0,2,0), y=(0,0,3). The complete presentation is
```
A = Z[x,y]/(x²−2x, y²−3y, xy).
```
The displayed map is surjective since t=x+y; the source spans 1,x,y, which are independent in the target. The lift at 2 sends x to zero and fixes y; the lift at 3 fixes x and sends y to zero. These maps commute and their product lands in the common section Z. At every other prime take the identity. Mod p, x^p=2^(p−1)x and y^p=3^(p−1)y, so the indicated map really reduces to Frobenius at every prime. The failure of one identical map to represent every prime is therefore no reason to enlarge this scalar order.

## The triangular or simplicial extension

Fix a simplicial complex K on n marked vertices and a positive integer d_i at each vertex. Put
```
A_K = Z[x_1,...,x_n]/(x_i²−d_i x_i,  ∏_{i in S} x_i for S not a face of K).
```
Squarefree monomials on faces span by reducing powers. They are independent: at a face T, evaluate x_i=d_i for i∈T and 0 otherwise. The evaluation matrix on the face set, ordered by size, is triangular with nonzero diagonal ∏_{i∈T} d_i. Thus the order is finite free of rank #faces and is split over Q, with one generic point per face. The evaluation determinant is ∏_{T∈K} ∏_{i∈T} d_i.

For each prime p, kill exactly the variables with p|d_i, fixing all others. The map preserves every defining relation. Its reduction agrees with Frobenius on every generator by x_i^p=d_i^(p−1)x_i, and the maps commute because each independently deletes a set of vertices. The family is compatible with quotients to subcomplexes (the extra nonfaces merely add relations). On marked points, the composite for a set of primes deletes the union of the corresponding vertices. This makes the equivariance a face-level fact, not an inference from separate residue counts.

The triangle with one missing face is already enough to distinguish one-prime adapters, one common map, and a commuting prime-indexed family. The scalar construction neither gives a projective integral model nor proves that its lifts are compatible with the original Lean endpoint estimate. It supplies a comparison criterion for a proposed lift: preserve coherent prime-indexed transport, not a single map required to represent all characteristics.
