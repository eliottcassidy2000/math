# A tight flattening forces a large opposite wire for modular group multiplication

Let A be a finite-dimensional local algebra of dimension D over a field k, with multiplication tensor. Consider a triangle network of wire dimensions a,b,c (pair spaces ab,ac,bc), with arbitrary linear vertex maps. If ab=D and it realizes multiplication, then c≥D.

Indeed the flattening at the ab vertex has rank D since multiplication by the identity recovers every input; this applies to any of the three vertices for a group algebra, and at either input vertex for any unital algebra. With the ab vertex an input, the dual map from the slice space A to the a-by-b matrices is an isomorphism. Fixing a rank-one matrix there gives a network slice of rank at most c: before the remaining vertex maps it is a rank-one matrix tensored with I_c. If c<D, all such matrices therefore correspond to nonunits of A. But the nonunits form a proper linear subspace (the Jacobson radical), and the rank-one matrices span the whole matrix space. Contradiction.

For the group algebra of an abelian p-group in characteristic p, one can use any vertex: the pairing given by coefficient of the identity in xy is nondegenerate and identifies the output with an input in the trilinear form. This proves the result for the C9 and C3×C3 elliptic translation laws in characteristic 3, even though their geometric ranks differ.

Here D=9. Sort a≤b≤c. Flattenings require ab≥9. If a=1, the product is at least 81; if a=2, at least 50; if a≥4, at least 64. At a=3,b=3 the lemma forces c≥9, hence product≥81; at a=3,b≥4 the product is at least 48. The first candidate is exactly (3,4,4), not (3,3,4) or (3,3,5). This is a lower bound, not a realization.

The proof uses the location of singular slices, not their number or the minimum slice rank. For a local algebra all singular slices lie in one proper linear subspace. In a diagonal (semisimple) model they lie on a union of coordinate hyperplanes, so this argument must not be transferred to it.
