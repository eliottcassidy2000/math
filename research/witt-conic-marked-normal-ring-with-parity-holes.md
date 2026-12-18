# The marked Witt conic algebra is normal despite holes in its degree support

Let R be the independently marked algebra on the three conic points, with the [sharp 19 generators](https://github.com/eliottcassidy2000/math/blob/0d28f63a6622ebc9249d7dd17e7b622dd3636d78/research/witt-conic-marked-algebra-sharp-nineteen-generators.md). Its multidegree support has the [odd parity holes](https://github.com/eliottcassidy2000/math/blob/48d40ebd8e5d050a6a5d9a96fc0dc2f7024dcd9f/research/heraclitus-witt-conic-three-cap-parity-holes.md), but **R itself is integrally closed**. The hole is in the projection to the four degree coordinates, not a missing integral element of the marked ring.

In the adapted chart at P_i, express a plane polynomial in coordinates A_i,B_i,C_i, where A_i is nonzero at P_i and C_i is its conic tangent. The valuation v_i assigns weights 0,1,2 to those coordinates. This is an actual valuation on K=F5(g,a,b): restrict first to polynomials, where initial forms multiply in a domain, and then extend by quotients. It agrees with the weighted order after dehomogenizing homogeneous forms.

On K(t1,t2,t3) extend v_i to a weighted Gauss valuation w_i by declaring w_i(t_i)=−1 and w_i(t_j)=0 for j≠i. On polynomials in the tags it is the minimum of v_i(F_n)−n_i over tagged coefficients F_n. The Laurent initial ring is a domain, so the minimum is multiplicative. Then
```
R = F5[g,a,b,t1,t2,t3] ∩ O(w1) ∩ O(w2) ∩ O(w3).
```
Distinct plane degrees do not cancel in v_i: initial monomials of distinct homogeneous degrees remain distinct in the associated graded. Thus taking the intersection allows every homogeneous component exactly when it satisfies the given marked inequality. Each valuation ring and the polynomial ring are integrally closed, so the intersection is integrally closed. Its fraction field is the full rational function field, since a nonzero singly marked line divided by the same unmarked line gives each tag.

For example, degree 2 with marks (3,1,1) is missing, but its double (4;6,2,2) occurs as Q times the square of the tangent at P1. The doubled witness is not obtained by taking a square of a missing element: the extra irreducible conic factor has odd multiplicity. The general distinction is between normality of the ring carrying actual simultaneous witnesses and saturation of the semigroup recording only where the witness spaces are nonzero.
