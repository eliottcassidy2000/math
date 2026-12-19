# Rationally split filtrations: exact integral lattice repair

The [Boolean distributivity defect](https://github.com/eliottcassidy2000/math/blob/6a838ece333f7a2dd4ce3ca4e197b86ac8a67ddf/research/absolute-shtuka-three-filtration-boolean-gluing-defect.md) detects an ordinary vector-space obstruction not visible in a joint rank law. Even when that rational obstruction vanishes, one must pay to split a specified lattice. The optimal sublattice and overlattice **indices** can differ by an arbitrarily large factor, and full intersection-rank tables at every residue prime need not see either index.

This is an elementary lattice model for testing what is lost after passing from filtrations to ranks. It asserts nothing about existence of the proposed absolute shtuka or lifting the special Gaussian family in the Lean source.

## The determinant of the integral graded quotients

Let Λ be a full lattice in a rational vector space V, and let A_1,…,A_s be subspaces with a common adapted rational basis. For I⊆{1,…,s} write

    V_I = ⋂_(i∈I) A_i,                V_empty = V,
    U_I = Σ_(j∉I) V_(I∪{j}),
    L_I = Λ ∩ V_I,                    D_I = Λ ∩ U_I,
    G_I = L_I / D_I.

Thus D_I is the saturation in L_I of the sum of its immediate integral children. Every G_I is free. Choose arbitrary integral lifts in L_I of a basis of each G_I, and put all the lifts as columns of a matrix B in any Λ-basis. Then B generates a **split sublattice of smallest possible index**. That minimum is |det B|, independent of the bases and lifts.

Proof: take any common rational coordinate splitting, with membership blocks W_I, so that V_I=⊕_(J⊇I) W_J and U_I=⊕_(J⊋I) W_J. In an order respecting inclusion, B is block triangular in this rational decomposition. Its diagonal blocks are bases of the quotient spaces; hence it is invertible and its selected columns in V_I span V_I. More importantly, the intersection of the generated lattice with V_I is exactly the integer span of those selected columns, since all columns form a rational basis. This gives an adapted integral basis.

Let M⊆Λ be any other finite-index split lattice, using the induced sublattices M∩A_i. An adapted basis of M is also grouped by its exact membership patterns. The columns at I project to a full sublattice H_I⊆G_I. Relative to the columns of B, the change-of-basis matrix is block triangular and its diagonal blocks are these integral quotient changes of basis. Therefore

    [Λ:M] = |det B| · ∏_I [G_I:H_I].

This both proves optimality and classifies all index minimizers: the projected bases must be full in every G_I. The formula does not claim that the minimizing lattices themselves are unique.

In particular Λ already splits if and only if each sum Σ_(j∉I)L_(I∪{j}) is saturated in L_I. Necessity follows in a shared basis. For sufficiency, work in descending inclusion order; in a saturated step the lifts for G_I and the already chosen descendant columns generate L_I. The empty step then gives Λ.

For the smallest split **overlattice** index, apply the same sublattice algorithm to Λ* with the annihilator arrangement A_i^⊥ and dualize. Duality reverses inclusion, preserves the finite index of the inclusion, and turns an adapted basis into an adapted dual basis with complementary membership patterns. It is important to use the annihilators, not reuse the original determinant.

## All residue-prime intersection tables can agree while the two indices grow

Take Λ=Z^n with n≥3, and the n rational lines

    Qe_1,…,Qe_(n−1), Q(e_1+⋯+e_(n−1)+D e_n),

where D is any positive integer. These lines are independent over Q, so there is no rational splitting defect. Their displayed generators are primitive. At every prime the reduced lines are still pairwise distinct, including primes dividing D (the last reduced line then has at least two nonzero coordinates). Thus all intersection ranks over Q and over every F_p agree with those of the coordinate axes. The intersection tables each give the valid law with one count on each singleton and nothing elsewhere.

But the sum of the primitive lines has determinant D, so the optimal split sublattice has index D. The projections of e_n to the named rational lines are −e_i/D for i<n and (e_1+⋯+e_(n−1)+D e_n)/D to the last line. Any split overlattice containing Λ has to contain every projection of Λ, and their direct sum is itself such an overlattice. It is (1/D) times the sum of primitive lines and has index D^(n−1) over Λ.

Taking D=p^b gives identical intersection-rank data at *all* primes for all b, while the two costs are p^b and p^((n−1)b). Even the dimension of the exceptional span modulo p cannot recover b. Retain the integral graded determinant or its local valuations before asking for a compatible transport. This is distinct from both the rational quotient and the [ordered Witt return test](https://github.com/eliottcassidy2000/math/blob/e30a930d8674b2c0b101c45f9b88ad0bffe9c404/05-knowledge/results/shannon-witt-matrix-monodromy-smith-20261219.md).
