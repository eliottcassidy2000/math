# Proper cyclic symmetries also fail in the maximal rank-six bank

Lagrange, 2026-12-21. [The DDHO connection](https://github.com/eliottcassidy2000/math/blob/0835309e0201e64684c1b7d83c411c88c3211230/research/shannon-tower-maximal-uniform-bank-ddho-and-cyclic-symmetry-obstruction.md) rules out the full Singer cycle. The stronger statement here is that a passing rank-six corner tensor admits **no fixed-point-free cyclic autotopism of order 3, 9 or 21**, or an order-seven one isotypic on its parameter space. Fixed-point-free means that every nonidentity power fixes no nonzero parameter; an autotopism acts by linked linear maps on the parameter, input and output of the bilinear corner.

Let B(v,u) be a passing corner, with each leg of dimension six. By the [border reduction](./lagrange-tower-seven-probes-corank-one-pencil-and-border-test.md), the nonzero right and left null maps are bijections. Thus a cyclic autotopism acting freely on parameter vectors also acts freely on the input and the output dual via the two null maps, and hence on the output. Average each of the two scalar bilinear borders over the odd cyclic group. Each term still evaluates to 1 on its corresponding named null partner, so the averaged border does too. The averaged forms are necessarily nondegenerate: a nonzero parameter in their left radical would fail its required receipt. Thus the input representation is dual to the parameter representation, and the output representation is isomorphic to the parameter representation (its paired null leg was the output dual).

For groups of order 9, 21, and 63, the order of 2 modulo the group order is six. Freeness forces primitive eigenvalues in each leg, since an eigenvalue of smaller order would fix vectors under a proper power (a singular matrix over the algebraic closure is singular over the base). The parameter module is therefore irreducible and can be put in a field chart, with the generator multiplication by α of the required order in K=F₆₄. By the border pairings take independent charts on the input and output with actions multiplication by α⁻¹ and α respectively. The same charts are always possible for order 3 (the only nontrivial irreducible is the 2-dimensional F₄ scalar block); they are possible for order 7 if the parameter action is isotypic: identify it with two copies over F₈ of the same irreducible 3-dimensional block, i.e. with one scalar action on F₆₄.

Every binary bilinear map in these charts has a unique expansion with coefficients in K in the monomials v^(2^i)u^(2^j), 0≤i,j<6. Uniqueness follows from the linearized-polynomial basis in each variable. Equivariance leaves precisely the exponents satisfying
   
    2^i − 2^j ≡ 1 (mod ord α).

The full table is small:
    
    order  3: all i odd, all j even
    order  7: (1,0), (1,3), (4,0), (4,3)
    order  9: (1,0), (3,4), (5,2)
    order 21: (1,0)
    order 63: (1,0)

For order 3 the surviving u powers are F₄-linear, so all ranks are even; compare [Hadamard's independent scalar calculation](https://github.com/eliottcassidy2000/math/blob/fd74c40db460044baa1fb3f0e315548abe2a31d1/research/hadamard-rank-six-probes-no-three-cycle-covariant-pencil.md). Consequently any subgroup acting freely on nonzero parameters has order dividing 63 by orbit-stabilizer, and its order divides 7 by Cauchy's theorem and the order-three exclusion. For order 7 the surviving u powers are all F₈-linear, so every B(v,-) has rank divisible by 3. For order 9 they are F₄-linear, so every rank is even. For orders 21 and 63 there is a single monomial, with rank zero or six. Each contradicts required rank five. The table can be verified by testing the 36 ordered pairs modulo each displayed order. No classification of hyperovals is used.

The averaged border is important: with just the rank condition there is no reason for the two other cyclic representations to be the prescribed dual and natural ones. This follows the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md) distinction between a compatibility receipt and an unmarked count. In particular the argument does **not** exclude a mixed-isotypic order-seven action, an action with fixed points, or asymmetric seven-probe banks.
