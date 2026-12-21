# Rank-one span obstruction on the nine-point modular wire triangle

For either nine-point point law in characteristic three, the [integer affine rank inequalities](heraclitus-elliptic-modular-wire-no-tight-cut-geometric-rank.md) give a wire product of at least 60. A multiplication-table construction gives product 81 for both laws, and the **cyclic** law has an extra rank-one-span obstruction for the (2,6,6) candidate at product 72. The follow-up below also excludes (3,4,5) for the cyclic law and raises its minimum product to at least 64. The (4,4,4) candidate remains open.

## Upper bound 81 for both, with a tight 3×3 cut

Write the group elements uniquely as u_i+v_j with i,j in {0,1,2}. For C9 take u_i=i and v_j=3j; for C3² use the two coordinate axes. Take an internal wire of dimension nine with basis G. When the first party selects the element u_i+v_j, the two smaller wires carry indices i,j. The other two parties' exact linear maps test the equality w=u_i+y and w=−v_j−z on this common nine-label basis. Summing w gives 1[u_i+v_j+y+z=0], with each accepted output counted just once, over any coefficient field. The dimensions are (3,3,9), so the tight cut forces c≥9 by Euler's tight-cut test and this particular shape is sharp.

## Why 2×6×6 cannot realize C9 in characteristic three

Work over an algebraic closure; ranks and restrictions survive scalar extension. Suppose a realization exists and look at the slice leg whose matrix shape is 2×6 with opposite wire of dimension 6. By conciseness its nine-dimensional dual embeds as a linear subspace S of the 12-dimensional matrix space. Every rank-one source matrix induces a target slice of rank at most 6 (before restriction its rank is 6). The algebra F̄₃[C9] is F̄₃[t]/(t⁹), and multiplication by t^j times a unit has rank 9−j. Thus all these rank-one matrices belong to the image of (t³), a fixed **six-dimensional linear subspace** U of S.

For every nonzero left vector u in the two-dimensional factor, S intersects u⊗F̄₃⁶ in dimension at least 9+6−12=3. Pick a basis e₁,e₂ and let A_i={v:e_i⊗v∈S}. Their two disjoint coordinate contributions lie in U, so each has dimension exactly three and they exhaust U. Applying the same dimension lower bound at e₁+e₂ now gives dim(A₁∩A₂)≥3; hence A₁=A₂=A and U=F̄₃²⊗A.

Quotient by U. The remaining three-dimensional subspace of 2×3 matrices contains no nonzero rank-one matrix: such a matrix lifts to a rank-one tensor with the same left vector, since any other lift differs by an element of U already in S. But a three-dimensional rank-one-free space of 2×3 matrices is impossible over an algebraically closed field. Projection to its first row would be injective (otherwise the matrix has only one nonzero row), so its second row is M times the first; an eigenvector of M produces a rank-one matrix. Contradiction.

For the split law the rank-at-most-six slices include the whole eight-dimensional radical, so the squeeze at dimension six really uses the cyclic law. The obstruction uses the **linear span of low-rank slices**, not the quantity of such slices or their maximum rank.

## Follow-up: product 60 fails for the cyclic law

Again extend scalars to the algebraic closure. With wires (3,4,5), the 3×4 slice space S would have dimension nine, and all rank-one matrices in S would give target slices of rank at most five. For the cyclic algebra these belong to (t⁴), a linear space of dimension five. But the span of rank-one matrices in any nine-dimensional subspace of 3×4 matrices has dimension **at least six**.

For the last assertion, use the natural duality between matrices and bilinear forms. Write L=S^⊥, a three-dimensional space of bilinear forms, interpreted as operators from the left-factor space to the dual right-factor space. A bilinear form B vanishes on all rank-one tensors in S iff for every left vector x the functional B(x,−) lies in {A(x,−): A∈L}. Indeed S contains x⊗y precisely when y annihilates that last evaluation space. The annihilator of the rank-one span is therefore exactly Ref(L), the algebraic reflexive closure. [Ambrozie, Kuzma and Müller, Theorem 2.7](https://users.math.cas.cz/~muller/refdef7.pdf#page=6) gives dim Ref(L)≤3·4/2=6 over an algebraically closed field. The rank-one span in the 12-dimensional matrix space has dimension at least 12−6=6, contradiction.

The affine-unit inequalities from the earlier work leave only (3,4,5) at product 60, and the only integer triple with all pair cuts ≥9 and product strictly between 60 and 64 is (3,3,7) at product 63. Its tight cut requires the third wire to have dimension at least 9, so it is excluded. The resulting brackets are **64–81 for C9** and **60–81 for C3²**. This separates admissible shapes, not yet the two optimal products.
