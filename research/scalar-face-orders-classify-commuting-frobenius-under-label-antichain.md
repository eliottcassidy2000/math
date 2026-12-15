# Classifying coherent Frobenius lifts on marked face orders

The [face-order construction](https://github.com/eliottcassidy2000/math/blob/6f44e94172e436d2b1dfec45404438d9cf50f1a8/research/project-zeros-scalar-commuting-frobenius-face-orders.md) supplies one commuting deletion family. Here is a classification of *all* lifts when vertex labels are a divisibility antichain. It also applies to the [maximal radical order](https://github.com/eliottcassidy2000/math/blob/039e932e71d16ef65b202cb4cdec2978e1b976c1/research/scalar-face-order-maximal-integral-deletion-frobenius.md), using its effective (radical) vertex labels.

## Exact marked criterion

Let K be a simplicial complex. View the ring in Q^K by face evaluation. Its integral basis consists of (f_S=w_S 1_{S⊆T}) as functions of a face T, where (w_S) is either the product of the vertex labels on S, or the radical of that product. Put (a_i=w_{\{i\}}), and (B_p=\{i:p\mid a_i\}). Both weights satisfy (w_S\mid w_T) for S⊆T, and p divides (w_S) exactly when S meets B_p.

A unital endomorphism is the pullback of a map π:K→K after extension to Q, since every generic point is a rational factor. The exact criterion for an integral Frobenius lift is that for each S, the pullback of f_S lies in this lattice and is congruent to (w_S^{p-1}f_S) modulo p times the lattice. This is an explicit finite test: the Möbius difference at T of a function g is (\sum_{U⊆T}(-1)^{|T\setminus U|}g(U)), which must be divisible by (w_T) for lattice membership. For the Frobenius defect it must be divisible by (p w_T). This tests all faces, not just the vertex generators in a radical order.

The singleton tests already imply a triangular restriction. A p-good vertex i is fixed as a bit on every face: pointwise reduction mod p uses the unit a_i. For i in B_p, the function (a_i1_{i∈π(T)}) lies in p times the lattice. Changing T to T without vertex j changes any lattice function by a multiple of (a_j), since only terms containing j can contribute. Hence, if the output bit at i actually depends on j, one must have
$$
p a_j\mid a_i.
$$
This remains necessary even for mixed-face weights.

## Antichain classification and commutativity

Assume distinct effective vertex labels are pairwise incomparable by divisibility (in particular they are unequal). The dependence condition excludes every j≠i, and also excludes j=i. Hence every output bit at a p-bad vertex is constant across all faces. Every candidate is therefore
`π_p(T)=(T∖B_p)∪C_p` with a fixed C_p⊆B_p. It is a lift **if and only if** U∪C_p is a face for every face U contained in the good complement. Necessity is the face-image condition. For sufficiency, if S∩B_p is not contained in C_p the pullback of f_S is zero. Otherwise it is `(w_S/w_(S∖B_p)) f_(S∖B_p)`. This is integral and, when S meets B_p, the quotient factor is divisible by p because the denominator is prime to p. Good-face functions are fixed and have the right mod-p Frobenius by Fermat's little theorem.

These lifts commute for p and q **exactly when their written bits agree on B_p∩B_q**. Each map is a constant write on its bad set and an identity on the complement, so the last write is the only possible disagreement. Across all primes a coherent family is consequently specified by one global subset C: use C_p=C∩B_p, subject to the face-image condition for each prime. The permitted global C form another simplicial complex, since removing a written vertex cannot create a nonface. This new complex parametrizes the families; it is not the original face complex.

Example: take the boundary of a triangle with labels 6,10,15. For p=2,3,5, the good complement consists of a single vertex and the bad pair can write at most one 1. Since the three bad pairs are all the pairs of vertices, a coherent C has size at most one. Thus there are exactly **four** coherent families, whereas the local lists supply **27** independent triples of valid lifts. The count holds for product and radical weights. On the filled triangle the corresponding coherent count is eight. For pairwise coprime labels, overlaps are absent: writing a bad vertex to 1 is possible exactly when it is a cone vertex of the original complex. The deletion family is unique if no such vertex occurs.

## Commutativity is not automatic without the restriction

On the filled edge with product labels 2,6, let the 2-lift put x₁↦2 and x₂↦0. Let the 3-lift put x₁↦x₁ and x₂↦3x₁. These preserve the two quadratic relations and reduce to the respective Frobenius maps. Their composites on x₂ give 6 and 0. So the deletion family remains available, but arbitrary local choices need not glue. This is an obstruction in an explicit finite integral model, not an obstruction to an absolute shtuka or to the released Lean projective construction.


**Squarefree corollary beyond antichains.** If every effective vertex label is squarefree, (p a_j\mid a_i) with p|a_i forces p∤a_j. Thus every bad output bit depends only on good input bits, all of which the lift fixes. Every individual p-lift is therefore idempotent, even on the maximal radical order when its effective labels are not an antichain. This does not force different p-lifts to commute: the 2,6 product-order example above already has squarefree effective labels and individually idempotent lifts. Equivalently, each p-lift is a section of the projection to good faces at the level of the generic face set, subject to the marked Möbius divisibilities.
