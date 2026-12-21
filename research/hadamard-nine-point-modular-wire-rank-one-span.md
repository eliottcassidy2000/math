# Rank-one span obstruction on the nine-point modular wire triangle

For either nine-point point law in characteristic three, the [integer affine rank inequalities](heraclitus-elliptic-modular-wire-no-tight-cut-geometric-rank.md) give a wire product of at least 60. A multiplication-table construction gives product 81 for both laws, and the **cyclic** law has an extra rank-one-span obstruction for the (2,6,6) candidate at product 72. This does not rule out the smaller candidates (3,4,5) or (4,4,4).

## Upper bound 81 for both, with a tight 3×3 cut

Write the group elements uniquely as u_i+v_j with i,j in {0,1,2}. For C9 take u_i=i and v_j=3j; for C3² use the two coordinate axes. Take an internal wire of dimension nine with basis G. When the first party selects the element u_i+v_j, the two smaller wires carry indices i,j. The other two parties' exact linear maps test the equality w=u_i+y and w=−v_j−z on this common nine-label basis. Summing w gives 1[u_i+v_j+y+z=0], with each accepted output counted just once, over any coefficient field. The dimensions are (3,3,9), so the tight cut forces c≥9 by Euler's tight-cut test and this particular shape is sharp.

## Why 2×6×6 cannot realize C9 in characteristic three

Work over an algebraic closure; ranks and restrictions survive scalar extension. Suppose a realization exists and look at the slice leg whose matrix shape is 2×6 with opposite wire of dimension 6. By conciseness its nine-dimensional dual embeds as a linear subspace S of the 12-dimensional matrix space. Every rank-one source matrix induces a target slice of rank at most 6 (before restriction its rank is 6). The algebra F̄₃[C9] is F̄₃[t]/(t⁹), and multiplication by t^j times a unit has rank 9−j. Thus all these rank-one matrices belong to the image of (t³), a fixed **six-dimensional linear subspace** U of S.

For every nonzero left vector u in the two-dimensional factor, S intersects u⊗F̄₃⁶ in dimension at least 9+6−12=3. Pick a basis e₁,e₂ and let A_i={v:e_i⊗v∈S}. Their two disjoint coordinate contributions lie in U, so each has dimension exactly three and they exhaust U. Applying the same dimension lower bound at e₁+e₂ now gives dim(A₁∩A₂)≥3; hence A₁=A₂=A and U=F̄₃²⊗A.

Quotient by U. The remaining three-dimensional subspace of 2×3 matrices contains no nonzero rank-one matrix: such a matrix lifts to a rank-one tensor with the same left vector, since any other lift differs by an element of U already in S. But a three-dimensional rank-one-free space of 2×3 matrices is impossible over an algebraically closed field. Projection to its first row would be injective (otherwise the matrix has only one nonzero row), so its second row is M times the first; an eigenvector of M produces a rank-one matrix. Contradiction.

For the split law the rank-at-most-six slices include the whole eight-dimensional radical, so the squeeze at dimension six really uses the cyclic law. The obstruction uses the **linear span of low-rank slices**, not the quantity of such slices or their maximum rank.
