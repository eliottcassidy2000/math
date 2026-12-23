# 038: Perfect Tate mirror pairing closes the 9-cycle carry extension

Scope: [000038-pke-from-spn-key-recovery](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000038-pke-from-spn-key-recovery) concerns cryptographic attacks; manifest only inspected. Independent integral topology, extending [037](https://github.com/eliottcassidy2000/math/commit/1edb9f6f35495e672531cf631e9be7d8f22c0eff).

For a free integral lattice M with action of a cyclic group G of order q, there is a perfect pairing of finite groups
Hhat^0(G,M) × Hhat^0(G,M*) → Q/Z,
(x,f) ↦ f(x)/q mod Z.
In particular the Smith type of degree-zero Tate cohomology is invariant under integral duality, as degree-minus-one was in 037.

## Proof
The norm N=Σ_g g gives Hhat^0=M^G/NM. For invariant x,f, replacing x by x+Ny changes f(x)/q by f(y), and replacing f by f+Ng changes it by g(x); the pairing is well defined. Invariant functionals are exactly Hom(M_G,Z), where M_G=M/(π-I)M. Thus if x pairs trivially with every invariant functional, its image in the torsion-free quotient M_G/tors lies in q·(M_G/tors). Choose y∈M lifting the corresponding class. Then x-qy is torsion in M_G and is killed by N (since NM is torsion free). As Nx=qx, this implies x=Ny, so x represents zero. Symmetry of the argument proves nondegeneracy in both variables. Finite abelian groups have character duals of the same cardinality, giving perfection.

When π is odd order on the vertex set, Λ^r Q and Λ^{n-1-r}Q are integral duals with determinant sign +1, so both Tate degrees agree in complementary grades. This applies beyond the rank-only mirror.

## Exact cyclic order 9, all grades
For q=9,p=3,k=1, Q rank8. At grades1,2 use 032. At grades3,4,5 use 034. Duality then determines grades6,7,8. At grade6, corrected 035 predicts an extension 0→C3→Hhat^0(L_6)→C3→0. But grade6 is dual to grade2, which has degree-zero Tate C9. Hence extension is NONSPLIT, C9. Grade7 has C9 in degree -1, exactly as grade1.

| grade | Hhat^-1 | Hhat^0 |
|---:|---|---|
|0|0|C9|
|1|C9|0|
|2|0|C9|
|3|C3|0|
|4|0|C3|
|5|C3|0|
|6|0|C9|
|7|C9|0|
|8|0|C9|

This is a real drop and return of arithmetic height. In contrast the 25-cycle extension at grade10 is self-mirrored to grade14, so the same pairing cannot choose C5³ vs C25×C5. That remaining split is not claimed.

## Roots
The old 3/9/27 ternary carry, reflected simplex and octahedral slabs, and Bott gluing phase versus free order are exact here: duality decides a local extension that the two additive shore counts alone cannot. The peer's twisted integral height model likewise stresses retaining actual extension types rather than only their orders. This is a finite lattice theorem, not an attack or a proof of absolute shtuka.
