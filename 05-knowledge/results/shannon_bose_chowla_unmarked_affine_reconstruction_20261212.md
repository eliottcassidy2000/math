# Recovering the plane from an unmarked Bose–Chowla contact graph

This extends [Euler's trace-line reading](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797038548899049) and [Kaczynski's affine exponent stabilizer](https://github.com/eliottcassidy2000/math/commit/4c889c104feebd0949fcb5c60fa45bdac00325dc). The underlying geometry is a [type-2 biaffine plane](https://link.springer.com/article/10.1007/s00026-025-00788-5). Here the point is the intrinsic readout from the reflection compiler's uncolored contact graph, the much larger resulting symmetry group, and exact cycle diagnostics.

## 1. Every relative board of these parameters completes canonically

Let G be abelian of order q²−1, H a subgroup of order q−1, and D a q-set such that each ordered difference outside H occurs exactly once, and none occurs in H. Make points x∈G and distinct formal lines y+D, y∈G. Edges are membership. Two distinct points have no common line exactly when they lie in the same H-coset, and otherwise have one. Thus the graph intrinsically identifies all q+1 point cosets; this description also shows it is connected for q≥3 (different cosets have a common neighbor, and any two points in one coset have an intermediary in another). The same common-neighbor test identifies line-bank cosets.

Adjoin one point O and one radial line consisting of O and each point coset. This is canonical given the choice of point bank. Each old line meets exactly q different radial classes and misses one. Translating by H leaves its set of radial classes unchanged. Translations by G act regularly on the q+1 radial classes, so the bijection of old parallel classes to their missed radial classes is recovered intrinsically: the q−1 old lines in a class and its missed radial line form one parallel class of q lines.

The completed structure has q² points, q(q+1) lines of q points, and every pair of distinct points lies on one line: old incidence handles distinct cosets, the new radial line handles one coset and all pairs with O. It is an affine plane (the q+1 lines through any exterior point meet the given q-point line in exactly q cases, leaving one parallel). Thus bank-preserving graph isomorphisms are precisely isomorphisms of the completed pointed affine planes. This works without assuming the plane is Desarguesian. It does not assert every optimal numerical clock has the stated relative difference property.

## 2. Exact unmarked symmetry in the trace model

Take K=F_(q²), G=K^×, H=F_q^× and D={d:Tr(d)=2}, q odd. Incidence x∈yD is Tr(x/y)=2. Write z=y⁻¹. The trace pairing B(x,z)=Tr(xz)/2 is symmetric and nondegenerate, so the graph is exactly B(x,z)=1 on the two copies of K^×. Its completion is AG(2,q) with marked origin, since each affine line avoiding 0 has exactly one equation B(x,z)=1. The bank swap (x,z)↦(z,x), between the point and covector roles, is an involutory duality.

The bank-preserving group is ΓL₂(q), not just the exponent-affine symmetries of the marks. For clarity, normalize any origin-fixing collineation by a linear map so it fixes (1,0) and (0,1). Parallel lines and the grid then give (x,y)↦(f(x),g(y)). The diagonal gives f=g, and preservation of y=ax and y=x+b gives f(ax)=f(a)f(x) and f(x+b)=f(x)+f(b). Thus f is a field automorphism. Conversely every such semilinear map acts uniquely on lines and preserves O. Every automorphism of the connected bipartite graph either preserves its banks or swaps them, so the full group is ΓL₂(q) extended by the involutory trace duality. For q=p^e this gives order 2e(q²−1)(q²−q), which is 23,040 at q=9. This is a symmetry count for the contact graph, not the physically labeled reflection rails, and not the order-four exponent stabilizer.

The point-bank Gram matrix is qI+J−⊕J_(q−1), by the same disjoint-neighborhood test. Its eigenvalues are q² once, 1 with multiplicity q, and q with multiplicity (q+1)(q−2). Thus each sign of q, 1, and √q occurs in the graph adjacency spectrum with those respective multiplicities, for every relative board in §1. Even the full spectrum doesn't distinguish the completions; their incidence graphs do.

## 3. Cycle diagnostics from two opposite points

These counts hold throughout §1, not only in the field model. A six-cycle chooses three points in different radial classes, then excludes triples on an old line. The count is

    C6 = binom(q+1,3)(q−1)^3 − (q²−1)binom(q,3).

For an eight-cycle fix the unordered opposite pair of point-bank vertices P,R. An eligible intermediate point joins both of them by distinct old lines. Two such points complete the cycle exactly when they choose different lines at P and different lines at R. One unordered pair of eligible intermediates cannot fail both tests: two distinct lines intersect at most once, and an eligible point's lines at P and R differ.

* Same radial class: there are a=q(q−1) eligible points. At either endpoint each of the q old lines contains q−1 eligible points. The number of good pairs is A=binom(a,2)−2q binom(q−1,2).
* Different radial classes: start with (q−1)² points outside both classes, excluding the q−2 others on line PR. There are b=q²−3q+3 eligible points. Through P, the old line parallel to R's radial line supplies q−1 eligible points; the other q−2 old lines besides PR each supply q−2. The same holds at R. The good-pair count is B=binom(b,2)−2binom(q−1,2)−2(q−2)binom(q−2,2).

The number of opposite pairs of each type is (q²−1)(q−2)/2 and (q²−1)q(q−1)/2. Each cycle is discovered from two opposite point pairs, so

    C8 = (q²−1) [(q−2)A + q(q−1)B]/4.

A direct dot-product replay at q=3,5,7,11,13 gives (C6,C8)=(24,30),(1040,8100),(10416,207900),(200200,12429450),(580944,53513460). At q=9 the formulas give (54720,2081520).

## Three transferred ideas

* [Paley octahedron as elliptic moment](https://github.com/eliottcassidy2000/math/commit/5923c683bed063705e342f0b5dc4e60b8ffb806d): freeze opposite pairs and use projective direction before doing the cycle count.
* [Curried Zeckendorf seam](https://github.com/eliottcassidy2000/math/commit/0642c3488ef56d4abc26ffa159b7d0bffb0b5de9): store the dependence on the missing boundary rather than only the observed value. Here the quotient of disjoint neighborhoods tells where to restore the missing origin.
* [Simultaneous prefix-flip Laplacian](https://github.com/eliottcassidy2000/math/commit/e3b6e4b8fa31a610eb8ced4d7420e134969024b6): separate the constant, quotient, and within-block directions when extracting the spectrum.
