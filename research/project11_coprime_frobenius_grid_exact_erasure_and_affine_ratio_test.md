# Coprime Frobenius grids: exact erasure prices from affine ratios

**PROVED for one fixed, normalized rank-three packet.** The [coprime-stride ratio classification](https://github.com/eliottcassidy2000/math/blob/997f0556ab389020ff8833589e598ccec76c68ee/research/project11_coprime_two_stride_all_ratio_degrees.md) gives the form (1,u,v), where u,v have coprime actual degrees A,B>=2 over F_p. Here is the full-row geometry of that same packet. It gives a flow algorithm for the lowest-cost fault-tolerant bank in binary characteristic, and also in the 3-by-4 model in every characteristic.

## All possible dependent triples

Let X={u,u^p,...,u^(p^(A−1))} and Y be the analogous orbit of v. On one projective period the Frobenius rows are exactly (1,x,y) for (x,y) in X×Y, because A and B are coprime. Any repetitions across longer ambient fields are repeats of these named rows.

Three distinct grid points can be collinear if they share their x-coordinate, or share their y-coordinate. Any other collinear triple must have three distinct values in both coordinates. Its dependence says
```
(x_3−x_1)/(x_2−x_1) = (y_3−y_1)/(y_2−y_1).
```
The left expression belongs to F_(p^A) and the right to F_(p^B); their intersection is F_p. Thus the condition is exactly equality of a shared **base-field affine ratio other than 0 or 1**. This also describes any non-axis line: once two points are fixed, every other point on that line in the grid must have a parameter in F_p, so there are at most p points on it.

In characteristic two there is no such ratio, so *only the two grid axes contribute dependent triples*. The same conclusion holds if min(A,B)=2, in any characteristic, because no non-axis line can then have three points.

## A nontrivial odd-field case: 3 by 4

Suppose (A,B)=(3,4). If mixed collinearity occurred, the three elements of X would lie on an affine F_p-line in their coefficient field. That line is Frobenius-stable. The three participating elements of Y would lie on another affine F_p-line; the triple and its Frobenius shift share two elements of the 4-cycle, so this line is also Frobenius-stable and contains the entire Y orbit. On each stable line, Frobenius acts as an affine permutation of F_p. A cycle length greater than one is either p (a nonzero translation) or the order of its nontrivial multiplier (a divisor of p−1 after shifting the fixed point). Having cycles of both lengths 3 and 4 therefore forces p≡1 mod 12; p=3 cannot give length 4 and characteristic two cannot give length 3 in this affine action.

Translate and scale each line. The X orbit is now the three cube roots of unity, and the Y orbit the four fourth roots of unity. All affine ratios of the cube-root triple satisfy λ²−λ+1=0; one sees this at any ordering and the set of roots is closed under permuting the three labels. Up to rotating the square and reordering a triple, its ratio is 1+i where i²=−1 (take 1,i,−1). For λ=1+i, λ²−λ+1=i≠0. Hence the two ratio sets are disjoint. So the axis-only conclusion holds on this grid over every prime field.

## Exact erasure acquisition when the only bad triples are axial

Choose n distinct grid labels with nonnegative prices and permit f erasures. Recovery of all three directions for *any* f erased labels means
```
n>=f+3   and   every row and column load <= n−f−1.
```
A nonspanning set is either contained in a row, contained in a column, or has at most two points. With the full grid offered and no prices the smallest n is
```
max(f+3, ceil(A(f+1)/(A−1)), ceil(B(f+1)/(B−1)))
```
provided this does not exceed AB; otherwise impossible. Indeed for a fixed n let D=n−f−1. A bipartite flow on the complete A-by-B graph with unit edge capacities and vertex capacity D has maximum min(AB,AD,BD) (by the elementary cut bound, or symmetrizing the size-min(A,B) complete blocks). Alternatively for any n at most that maximum, send n/AB uniformly on every edge and use integrality to obtain a literal n-edge bank. Rearranging its three inequalities gives the formula. For restricted/weighted supply use only offered edges and take an integral **minimum-cost** bipartite flow of value n under these capacities, then minimize over n. This is polynomial in the explicit list of available reads. If repeated observations are sold separately they require separate capacities and a two-distinct-sites check; the stated rule assumes one read per grid address.

For the 2-by-3 grid the budgets for zero, one and two erasures are 3,4,6, recovering the [degree-six two-line result](https://github.com/eliottcassidy2000/math/blob/8e2cc7e7fc95aaad06ce484ade90a878f0851a2b/research/project11_degree_six_rank_three_binary_frobenius_complete_census.md). On the 3-by-4 grid the budgets for f=0 through 8 are 3,4,5,6,8,9,11,12,impossible, provided the axes-only criterion applies, as proved above for every p. (Here the largest feasible f is 7 because the full grid's largest axial load is 4.)

For other odd-p grids the ratio classification is exact but axial capacity alone may fail at small prescribed maximum nonspanning load. If n−f−1>=p, all non-axis lines already fit that bound, so the same flow test is exact; below p one must test the matched-ratio lines as well. Unlike the [prime-partition flow problem for universal rank-two banks](https://github.com/eliottcassidy2000/math/blob/a0490c2cb58e3fd21c04313d908001f569fc5282/research/project11_restricted_frobenius_erasure_bank_two_three_prime_boundary.md), these two shores are the actual coordinate orbits of one supplied rank-three witness. The result does not show that the released pivot has this grid form, and neither rank nor the erasure test provides a common integral pivot.
