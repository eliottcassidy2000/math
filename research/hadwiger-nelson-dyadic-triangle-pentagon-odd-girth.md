# Dyadic unit-distance planes: an exact triangle–pentagon transition

Let K be a finite extension of Q₂ and consider the graph on K² with edge condition (x−x′)²+(y−y′)²=1, where no ordering or metric on K is needed. Write q for the residue-field cardinality. Then:

| K[i] (the quadratic algebra given by i²=−1) | Odd girth of the unit-distance graph |
|---|---|
| ramified quadratic field | no odd cycle, and the graph is 2-colorable |
| unramified quadratic field, q≡2 mod 3 | 3 |
| unramified quadratic field, q≡1 mod 3 | 5 |
| split | 3 if √3 lies in K, 5 otherwise |

The distinction is an exact local version of the odd-cycle 3-to-5 motif. For global context, [Moorhouse's bipartite odd-degree result and the residue-field approach](https://github.com/kooshi/hadwiger-nelson#the-results) concern real number fields. The converse local cases below do not assert that their p-adic coordinates lift to the corresponding real number field.

## Ramified: a residue color is forced

Identify K² with K(i). Norm-one elements are integral units, and in a ramified quadratic extension conjugation acts trivially on the residue field. Thus their residues satisfy z²=1 and equal 1 in characteristic two. Choose an F₂-linear functional on the residue field sending 1 to 1, and color each additive coset of the integers by that functional applied after translation to that coset. Every edge remains in a coset and reverses its color.

In particular this applies whenever the absolute dyadic ramification index e of K is odd. Indeed in a split or unramified extension the integral normalized valuation would give 2v(i−1)=e from (i−1)²=−2i, impossible. Every real number field of odd degree has some odd ramification index at 2, by the sum of the local degrees. The same residue argument colors its plane. In the rational plane, the primitive Pythagorean directions built by the ternary Berggren tree reduce to the same color flip; putting arbitrary numbers of those steps together cannot produce an odd closed walk.

## Unramified: odd girth is three or five, even for huge q

Let U⊂F_(q²) be the norm-one directions. It is cyclic of order q+1. For u,v,w∈U with u+v+w=0, divide by w: a=u/w and b=v/w obey a+b=1 and both have norm one. Norm(1+a)=a+a^q=1 in characteristic two, which forces a²+a+1=0. Conversely the roots of that equation give a triangle when 3 divides q+1.

Any nonzero s in the residue plane occurs as an unordered pair sum of *at most one* pair of distinct members of U. The equations Norm(x)=Norm(x+s)=1 subtract to a nontrivial affine trace-line equation in x, and the norm restricted to that line is a quadratic with nonzero leading coefficient. Its at most two solutions are exchanged by x↦x+s. Therefore the pair sums form a set P of size q(q+1)/2, strictly more than half the plane. For every s∈U, P∩(P+s) is nonempty. If there is no triangle, the two pairs from this intersection are disjoint (a repeated member would make a three-term relation) and neither contains s for the same reason. They supply five distinct norm-one directions summing to zero.

These relations lift. The unramified norm-one torus is smooth, and modulo 2 the tangent direction at a member z∈U inside the residue plane is z F_q, because the trace-zero line of F_(q²)/F_q is F_q in characteristic two. Distinct members of U have distinct tangent lines: their ratio cannot belong to F_q^× unless it is 1. Hence the addition map from three or five norm-one directions to the plane has surjective derivative at the residue solution. Multivariable Hensel lifting applies to the norm constraints together with the two coordinate-sum constraints. Partial sums form an odd closed walk, giving an odd cycle of length at most five. Reduction rules out triangles when 3 does not divide q+1, so that case has odd girth exactly five. If it does divide, lift the three-term relation instead.

## Split: a five-step witness over the original local field

Under the linear change (x,y)↦(x+iy,x−iy), norm-one steps are (u,u^(-1)). Work inside the copy of Q₂ in K. Let a,b be the roots of X²−10X+80/17: the discriminant is 4·345/17 and 345/17≡1 mod 8, so both nonzero roots lie in Q₂. The five scalars 1,1,8,−a,−b have sum zero, and their reciprocals also sum to zero. They give a five-step closed walk. A unit triangle in any characteristic-zero field is possible exactly when √3 lies there: rotate the first step to (1,0) by its determinant-one orthogonal matrix, and the third vertex must have coordinates (1/2,±√3/2). Thus the split odd girth is three or five as claimed.

This gives a genuine degree-two obstruction and explains what is special about the first odd cycle in a local chart. It neither changes the planar Hadwiger–Nelson bounds over R nor rules out a further Fermat prime.
