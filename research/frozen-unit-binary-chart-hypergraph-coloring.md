# Frozen determinant units over a binary chart encode hypergraph two-coloring

The [one-movable-column Smith test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f8853aa911605404f863bd6b9d06ad4bf679a8f8/sources/frozen-unit-anchors-exact-finite-modulus-test.md) fixes a sign vector automatically once the base modulus is at least 3. The preceding binary chart is fundamentally different: with a growing dimension and a list of designated tests, choosing the common signs is NP-complete, even with saturated frozen spans and only 0/1 cofactor rows of weights 1 and 3. In this restricted family, **modulus 8 always certifies liftability exactly, while modulus 4 never rejects**. This is about exact determinant units in the frozen comparison model, not any source shtuka sections.

## Realize the cofactors by actual frozen columns

For an n-vertex 3-uniform hypergraph, take one common movable column x of length n with every coordinate odd. Include one named determinant test for each coordinate x_i, and one for each hyperedge e, with determinant (up to a fixed orientation) equal to the sum of the three x_i on e.

Indeed, for any proposed cofactor row c with coefficients in {0,1} and not all zero, choose j with c_j=1. Use the n−1 frozen columns e_i−c_i e_j (i≠j) where e_i are the coordinate vectors. The frozen columns are an integral basis of the kernel of c, which is saturated, and adjoining e_j gives a unimodular basis. Adjoining x instead therefore has determinant ±c·x. Reorder to fix the sign if desired. All anchor entries can be chosen from {−1,0,1}. The tests are the specified groups of frozen columns with the shared x; there is no requirement that arbitrary cross-group mixtures generate.

## Exact equivalence and complexity

The coordinate unit tests force x_i∈{−1,+1}. A triple sum has absolute value one exactly when both signs occur in its edge; otherwise it has absolute value three. Thus global unit lifts are in bijection with named proper 2-colorings, not just equivalent in existence. With the coordinate tests held, the minimum number of failed triple determinants equals the minimum number of monochromatic edges.

The source problem is [Schaefer's monotone not-all-equal satisfiability](https://www.khoury.northeastern.edu/home/lieber/courses/csg260/f06/materials/papers/max-sat/p216-schaefer.pdf) (problem NP2). To restrict the formulation with sets of size at most three to distinct triples, replace a two-set {a,b} by {a,b,u}, {a,b,v}, {a,b,w}, {u,v,w}, with private fresh variables u,v,w. Equal a,b would force the last triple constant; unequal a,b allow any mixed assignment on u,v,w. A singleton or empty requirement is already unsatisfiable and can map to the fixed Fano example below. This is a polynomial reduction using explicit anchors, and the sign assignment itself is a polynomial certificate.

## A sharp dyadic precision cutoff

Modulo 4 every proposed determinant for every odd x is odd, hence already a residue ±1. Modulo 8 the coordinate tests force each coordinate to be represented by its sign. Evaluating each triple on those signs gives one of −3,−1,1,3, and only −1 and 1 pass modulo 8. Consequently every successful residue vector modulo 8 lifts by taking exactly its coordinate signs. There is no search through high integer magnitudes; the entire obstruction is one shared Boolean orientation.

A hostile example uses the Fano lines {a,b,a xor b} on the seven nonzero binary triples. Every pair of vertices belongs to one line. If all seven lines were mixed, each would contain exactly one same-color pair, so there would be exactly seven same-color pairs. But partitioning seven vertices into two color classes gives at least binom(3,2)+binom(4,2)=9. Thus this chart passes modulo 4 but fails already modulo 8. An exact enumeration of the 128 sign assignments gives 70 with one failed triple, 42 with two, 14 with four, and 2 with seven. In particular one violated determinant is achievable, without a global unit lift.

This complements the [graphic cut-space result for affine sign lifts](https://github.com/eliottcassidy2000/math/blob/c83f88572fe2ec36800c79e02a4ebfbde8481afb/research/signed-affine-boolean-lifts-graphic-cut-space-rigidity.md): a bounded affine coordinate sees at most two active Boolean inputs, but one shared column with unit conditions on three-input sums brings in the full 3-uniform coloring problem. The finite modulus certificate is sharp in this family; it does not make the certificate easy to find.
