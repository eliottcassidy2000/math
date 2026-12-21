# The first centerless shortest tall rung is not complete

In the minimal-field rotation family with p≥5, e=3, T=4, [Euler proves rung six is first centerless](https://github.com/eliottcassidy2000/math/blob/533125be4e18933b4b0334958a6f427ce461f597/research/euler-shortest-tall-borderline-sixth-centerless.md). In fact rung six has a subgroup of outer automorphisms with quotient PGL₂(F_p), so the first complete rung is at least seven.

Write the fifth group as C_p×B, with B=J×B_0 centerless, using the determinant retraction. Here J is the complete ramp companion, (J_ab)_p=C_(p²)², and its perfect residual I is a product of copies of the seed simple group PSL_(p³)(F_q), with trivial centralizer in J. The other factors of B_0 have no such simple composition factor: the old affine factor and the [fifth matrix factor](https://github.com/eliottcassidy2000/math/blob/24325f11c908beaac9a30663b520092900e9a22d/research/euler-borderline-fifth-center-seam-determinant.md) have only cyclic and PSL₂(F_p) composition factors. For the matrix factor reduce modulo p: the kernel and the upper radical are p-groups and the remaining nonabelian part comes from GL₂(F_p). The cross-Hom bank is abelian, and removing the central C_p creates no further composition factors.

It follows that I is characteristic in B: the projection of its image to B_0 would otherwise be a nontrivial quotient of a direct product of copies of the seed simple group. Its projection to J lies in the perfect residual, since J/I is solvable. Thus C_B(I)=B_0 is characteristic; also C_B(B_0)=J is characteristic because B_0 is centerless. In particular Aut(B)=Aut(J)×Aut(B_0).

Taking ordinary Aut of C_p×B gives
```
G_6 = (V_J ⊕ V_0) ⋊ (F_p^× × Aut(J) × Aut(B_0)),
V_J = Hom(J_ab,C_p) = F_p²,
V_0 = Hom((B_0)_ab,C_p).
```
The formula follows by restricting to the characteristic center and passing to its quotient: the remaining freedom is exactly a central homomorphism B→C_p. On V_J, Aut(J) acts trivially because J is complete, Aut(B_0) acts trivially because the factors are separated, and F_p^× acts by the common scalar. Consequently every GL₂(F_p) change of basis on V_J, extended by identity on V_0 and the entire acting group, is an actual automorphism of G_6. Inner automorphisms act on V_J by scalars only. Conversely the scalar changes on V_J alone need not all be inner, since a scalar on the acting shore can also affect V_0. Thus the image of this GL₂ in Out(G_6) has kernel contained in the scalar group, and its restriction to SL₂ has kernel contained in ±I. In particular Out(G_6) has a subgroup with quotient PGL₂(F_p), and contains a subgroup isomorphic to PSL₂(F_p) or SL₂(F_p). No assertion of an actual PGL₂ subgroup is needed.

The same test works whenever the previous rung is B×C_p, the characteristic complete factor J of B has at least two independent mod-p characters, and the rest of B is characteristic. The center has vanished, but changing the basis of the two independent marked slopes has not yet become an inner operation. This is distinct from the [exact e=2 binary-bank formula](https://github.com/eliottcassidy2000/math/blob/d0c3b0db56c820e3532e690514a79b78ca545915/research/riemann-e2-perfect-rotation-first-complete-rung.md). It does not prove rung seven is complete.
