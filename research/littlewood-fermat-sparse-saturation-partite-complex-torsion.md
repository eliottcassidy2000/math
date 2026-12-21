# Torsion criterion for arbitrary sparse Fermat phase boards

For a complex Fermat hypersurface of degree d≥3 and dimension 2k, fix one matching of the coordinates into k+1 pairs. Mark an *arbitrary* subset S of the d^(k+1) corresponding planes, and include H=h^k. Write U for the unmarked tuples. Make a (k+1)-partite simplicial complex K_U with each phase alphabet a vertex part, every face of size at most k using at most one vertex per part, and with top faces exactly U. Then the **entire saturation quotient of the marked cycle lattice** is the torsion subgroup of H_(k−1)(K_U; Z) for k≥1. In particular, proper Cartesian boxes are saturated, but general sparse boards need not be. This is a statement about complex integral cycle-class lattices, not the pinned residue or the entire middle Hodge lattice.

## Presentation from the marked tests

Take the free tensor F=(Z^d)^(tensor k+1) with tuple basis. Each coordinate line is a fiber over k fixed pair labels, and consists of the d possible labels in the other pair. The sum of its d plane classes is H: cut by the k fixed linear equations and factor the remaining Fermat binary form into d distinct linear forms. This gives multiplicity one for each component. Hence modulo H the lattice of all same-matching planes is a quotient of W=F/(coordinate-line sums). This W is the tensor of k+1 copies of Z^d/Z·(1,…,1); in particular it is free with tensor basis from any choice of d−1 phases in each part.

That tensor basis lifts to the corresponding proper phase box. Its plane classes together with H are independent and primitive in the full integral middle lattice by the [Pham path-unit proof](./littlewood-fermat-phase-boxes-saturation-ruling-parity-dichotomy.md). Line-sum substitution expresses every other plane in this box basis and H. Therefore the quotient by H is *exactly* W, with no additional relations or saturation defect for the full same-matching lattice.

The saturation quotient for H and the S-planes is consequently the torsion of W/<S>. Kill S first in F. The resulting presentation has generators U and one relation per coordinate line, namely the sum of unmarked tuples on that line. In K_U a coordinate line is named by the ridge obtained by omitting the varying phase. If top faces are oriented in part order, the sign in the simplicial boundary is determined only by the omitted part. Changing signs on ridge rows removes all those signs. Thus the relation matrix is the transpose of the integral top boundary matrix, up to these signs. A matrix and its transpose have equal nonzero Smith factors, so its torsion is the torsion in the cokernel of the top boundary. The next boundary maps that cokernel onto a free abelian subgroup, with kernel H_(k−1). This proves the criterion.

## A concrete dyadic defect

Let k=2. Start with the six-vertex triangulation of the real projective plane with triangles
```
123 124 135 146 156 236 245 256 345 346
```
Its 15 edges each occur twice and every vertex link is a cycle. It is connected and has Euler characteristic 1, so it is a closed real projective plane. Give its barycentric subdivision the three vertex parts “original vertices”, “original edges”, and “original triangles”, of sizes 6,15,10. At Fermat degree 16, embed each part in its phase alphabet and leave unmarked exactly the chains vertex < edge < triangle. These are 60 tuples. Declare every other tuple marked. Adding the unused lower-dimensional faces of the complete tripartite skeleton changes H_1 at most by a free summand: there are no extra triangles, and the inclusion of the old graph-cycle lattice into the enlarged graph-cycle lattice has torsion-free quotient (read the coefficients of newly added edges). Therefore the saturation quotient of this explicitly marked plane lattice is Z/2.

This supplies a genuine transfer of a topological defect to a named arithmetic-geometric observation board. The location of the missing triples matters, not just the number of marks at each phase.
