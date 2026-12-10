# Crossing chains have an explicit leading constant and only one generic ambiguity

December 10, 2026. Extends the [positive crossing-chain spectrum and mixed residue dimensions](slack_seminar_chan_pak_multiflip_full_logarithmic_exponent_20261210.md). For k>=2 the number of distinct gains up to X in that one chain construction is
```
(log X)^(2k−1) / [2 (2k−1)! (log 2)^k (log 3)^(k−1)]
 + O_k((log X)^(2k−2)).
```
Outside a finite union of proper rational affine hyperplanes in the gap lattice, the only equal-gain ambiguity is reflection of the chain. For k=1 the same formula without 2 in the denominator holds. The displayed leading term also counts the zero class modulo any fixed power of two. This is a constant for one particular chain family, not for the whole fixed-flip spectrum.

## Collisions become finitely many affine systems

Write G(g)=sum_B c_B M_B(g) with nonempty B, g=(x_1,...,x_k,y_1,...,y_(k−1)), and
```
v_2(M_B)=sum_(i∈B) x_i + sum_(exactly one of i,i+1 ∈ B) y_i;
v_3(M_B)=sum_(both i,i+1 ∈ B) y_i.
```
All c_B are positive. A collision G(g)=G(g') can be partitioned into minimal zero subsums of its signed terms. In each block divide by the last monomial. The [Evertse–Schlickewei–Schmidt theorem](https://annals.math.princeton.edu/2002/155-3/p04) supplies a finite list of unit-ratio vectors for each fixed signed block; the sum has constant coefficients and is nondegenerate by minimality. Taking 2- and 3-adic valuations of fixed ratios yields affine linear equations in (g,g'). Conversely any point in one of those systems satisfies the original equality because the ratios determine the units. Thus the exact collision relation is a finite union of affine systems in integer coordinates intersected with the positive orthant. No effectiveness of enumerating the unit-ratio list is assumed.

If any block contains two terms from the g-side, their fixed ratio puts g on a proper affine hyperplane, since distinct B have distinct private-coordinate exponent vectors. Otherwise each block has exactly one term of each sign: each requires at least one positive term, there are the same total numbers of positive and negative terms, and every positive term is alone on its side. Drop all paired systems projecting into a proper affine subspace of g-space. A remaining system matches individual terms by a permutation of the nonempty subsets, and the independent monomial readings imply that g' is an affine function of g of full rank.

## Full-dimensional paired systems preserve the chain

In the homogeneous linear part of a paired system, the 3-adic valuations use only y. They span all y-directions, since adjacent pairs give the unit coordinate vectors. The linear part y' is therefore independent of x and invertible on y. It preserves the multiset of subset-induced edge indicators. Its transpose preserves the orthant spanned by the indicators, hence permutes extreme rays with positive scales; as the largest nonzero entry in each coordinate of all the indicators is 1, all the scales are 1. It follows that the linear part of y' is a permutation of y.

Next, compare the 2-adic linear parts modulo the y-directions. The private exponent vectors are all the nonzero Boolean subset indicators. By the same orthant and largest-entry argument, x' modulo y and affine constants is a permutation of x. In particular which subsets correspond is exactly the induced permutation of vertices of the chain. Comparing 3-adic readings on two-element subsets now forces this vertex permutation to preserve adjacency; it is identity or chain reflection. Reflection is an actual symmetry: reverse the order of the spine and take the converse of all arcs, then reverse each Hamilton path. It preserves the coefficient associated to the reflected subset, by the same bijection on core orders.

Consequently in every full-dimensional paired system the two matched monomials themselves are equal after undoing the reflection, not just equal up to constants. The adjacent-pair and singleton valuation decoder gives g'=g after that operation. This proves the reflection classification away from the exceptional hyperplanes.

## Counting the positive addresses

The all-selected monomial dominates every other monomial coordinatewise. Hence log G(g) differs by a bounded constant from
```
(log 2) sum x_i + (log 3) sum y_i.
```
Counting positive lattice points in this simplex gives the stated volume constant before division by 2, with O_k((log X)^(2k−2)) boundary error. Each proper affine exceptional hyperplane contributes at most that error order; the fixed space of reflection is also proper for k>=2. Thus there are generically two addresses per gain. The nonzero residue result in the preceding note loses at least one dimension for k=2 and at least two for k>=3; hence for a dyadic modulus restriction to zero does not change the leading constant.

## Existential leading constants in all fixed residue classes

More generally the collision relation above and the modular chamber rule are Presburger-definable. Select the lexicographically first representative of each gain in the residue class; this remains Presburger-definable. By quantifier elimination (equivalently [Ginsburg–Spanier semilinearity](https://msp.org/pjm/1966/16-2/pjm-v16-n2-p09-p.pdf)), partition it into finitely many disjoint regions given by affine linear inequalities and congruences. Each region is a lattice coset in a polyhedron. Intersect with the bounding simplex with parameter log X, allowing an O(1) change in that parameter. Ordinary lattice counting on each polyhedron gives a leading volume in the dimension of its recession cone and an error one order down: bounded transverse lattice sections reduce to finitely many cosets parallel to the cone, then only a bounded-thickness neighborhood of the scaled facets contributes the error. Thus in every infinite residue class the count is c*(log X)^d+O((log X)^(d−1)), c>0, with d from the previous chamber test. This gives existence of all leading constants without representing them as effective numbers when the unit-equation solution sets have not been computed.
