# Every prime dividing the order suffices for marked reconstruction

The [marked critical pairing](https://github.com/eliottcassidy2000/math/commit/4f4f3c084070afe003117c4aaa69da73d27c7405) reconstructs a doubly regular tournament directly modulo n. One does not actually need all of n. **For every prime p|n, its reduction modulo p already reconstructs the named tournament**, even at p=3 where the two oriented cyclic triples collide. In the latter case the decoder is an explicit 2-SAT system. This concerns the marked pairing, not the group without the vertex classes.

## The top-height quotient is enough

Write p^f||n, and let K_p be the p-primary critical group. The normalized form Ω=n times the critical pairing is read modulo n. Its reduction modulo p on K_p has radical K_p[p^(f−1)]. Indeed perfection identifies the pairing functional of an element of order p^j with an image of order exactly p^j; in the normalized Z/p^f coordinates, that image vanishes modulo p iff j≤f−1. Thus the reduction lives on the symplectic F_p space
```
V_p = K_p / K_p[p^(f−1)].
```
Its dimension is the multiplicity e_f of the top reduced Smith factor, equivalently e₀−2 by the [DRT Smith reflection](https://github.com/eliottcassidy2000/each-problem/commit/bc3d7d2364b698b60a36c71c3a1978d06aaa32d8). Keep only the n−1 root-difference marks in this space and their alternating pairing. In particular the Paley(27) matrix, despite the three-layer local Smith filtration, reconstructs from its named marks in F₃^6. The full order-27 family uses dimensions 6,8,10,12.

For p≥5 the four residues ±2,±6 are distinct. Thus direct signed circulation lifting and the row-sum decoder of the source already work.

## The collapsed p=3 case

Fix a root r. Put T_ij=Ω(κ_ri,κ_rj)/2 in F₃, and write a_i=S_ri∈{+1,−1} for i≠r, a_r=0. Any choice of the a_i yields candidate entries
```
S_ij = T_ij − a_i + a_j mod 3.
```
A valid tournament is obtained exactly when every off-diagonal entry is nonzero, as this expression is skew and the nonzero F₃ elements lift uniquely to signs. Each ordered pair constraint forbids the Boolean assignments (a_i,a_j) for which the residue is zero. Exclude each such assignment with a two-literal clause. This makes an explicit O(n²)-clause 2-SAT instance. A solution exists by assumption.

To prove uniqueness, compare the true DRT S with any other satisfying tournament S'. Let δ_i=a'_i−a_i in F₃. If δ_i=δ_j then the arc is unchanged. Otherwise S'_ij=−S_ij and hence S_ij=δ_j−δ_i in F₃. In particular all arcs in S between any two different δ-classes are uniform, so every δ-class is a module of S. If the partition is nonconstant, it uses at most three classes, one of size at least two, giving a nontrivial proper module.

No DRT has such a module. If a module M contains two distinct sites i,j, their sign rows agree on every site outside M. The squared distance of those two rows is 2n by SSᵀ=nI−J. Inside M it is at most 4(|M|−2)+2, since their two own positions each contribute one. Hence |M|≥(n+3)/2. But an outside vertex of a regular tournament cannot dominate or be dominated by a set of that size: its in- and out-degrees are only (n−1)/2. Thus the partition by δ is constant and, since δ_r=0, the two solutions coincide. The argument excludes even nonregular competing tournaments.

The rank of the rooted pairing table over p is exactly e_f: the rooted marked classes span K_p and their images span V_p, on which the pairing is nondegenerate. Hence this gives an intrinsic finite-field dimension bound for the reconstruction rather than a coordinate description depending on a Smith basis.
