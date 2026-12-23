# Raised-row double jets on the smaller shore: exact mixed rank

Ordered session 112. [Pinned heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000112-quantum-feistel-beyond-birthday/README.md). Independent geometry.

Session 111 treated k raised points on one row of the a-row/b-column grid when a≥b. The missing case a<b has a genuine overlapping derivative loss. For algebraically generic lines the following formula closes the same-row problem at ALL a,b.

Keep base multiplicity r, raise k points on a single row to r+2. At degree D put d_j=rb+j(a−b), ℓ_j=D−d_j. The leading penalty rank is Σ_j min(k,max(0,ℓ_j+1)). The two boundary next-order ranks are min(k,max(0,ℓ₀−k+1)) (tangent) and min(k,max(0,ℓ_r)) (normal).

For every interior next-order index j=1,…,r define
p_j=max(0,ℓ_(j−1)),
q_j=max(0,ℓ_j−k+1),
o_j=max(0,ℓ_(j−1)−a+1).
Its **exact rank is min(k,p_j+q_j−o_j)**.
Sum these ranks and the boundary and leading terms for the exact total penalty at any D.

## Proof of the new overlap term

Choose an affine coordinate x along the marked row, using a generic hyperplane at infinity. Denote by A_out the product of the other a−1 row factors restricted to this row. Denote by B_out the product of the b−k column factors whose crossings are not selected. Both are univariate polynomials with disjoint roots (algebraically generic). The chosen k point coordinates avoid their roots.

As in 111, the coefficient of generator A^j B^(r−j) must vanish at all k selected points before entering the next-order layer. Its normal derivative space in local coordinate A consists of evaluations P/A_out with deg P≤ℓ_j−1, up to a fixed nonzero common factor. Its tangent derivative space in local coordinate B consists of evaluations Q/B_out with deg Q≤ℓ_j−k. This follows because on the row B is the product of selected crossing factors and B_out, so at a selected root the derivative of the selected product cancels the corresponding factor in B's derivative. When the tangent space is nonzero (ℓ_j≥k), all normal derivatives can vary independently via multiplication by the common row line, so the two types decouple. If there is no tangent space, the normal contribution is already exact.

The interior next-order monomial with exponent j is the sum of normal derivatives from generator j−1 and tangent derivatives from generator j. Multiply their evaluation vectors by the nonzero pointwise diagonal A_out B_out. The univariate polynomial space becomes
B_out·C[x]_{≤ℓ_(j−1)−1} + A_out·C[x]_{≤ℓ_j−k}.
Both terms have maximal degree L=b−k+ℓ_(j−1)−1 because ℓ_j−ℓ_(j−1)=b−a. As A_out,B_out are coprime, their intersection is products A_out B_out times polynomials of degree ≤ℓ_(j−1)−a. Dimensions are exactly p_j,q_j,o_j. Evaluation on k generic points gives rank the smaller of k and the polynomial space dimension: any finite-dimensional univariate polynomial space evaluates to full possible rank at generic points by selecting them successively outside the zeros of a nonzero remaining kernel polynomial. The selected column roots are independent of the unselected column roots and other-row intersections in a generic line arrangement. Multiplying back the diagonal does not change rank. This proves the formula.

For a≥b it recovers predecessor absorption: whenever tangent nonzero, the preceding normal space already has rank k. For arbitrary lines with special coincidences beyond the assumed transverse crossings the displayed number is an upper bound by polynomial-space dimension; genericity is used to attain it.

## Example

a=2,b=5,r=1,k=5 (all five points of the smaller-shore row raised). d₀=5,d₁=2. Total penalty ranks at degrees 2..11 are
1,3,5,8,12,15,17,19,21,22.
At degree7, ℓ₀=2,ℓ₁=5, normal count2 plus tangent count1 look like three checks; the common divisible polynomial contributes overlap1, leaving precisely two. This is an actual overlap, not saturation at k. Eventually rank=25 =5(2r+3), and the formula gives degree-by-degree arrival.

## Connections

The unequal-grid syzygy shelf now appears INSIDE a single next-order tangent coefficient, rather than between ambient sections: the lost dimension is exactly one common divisible polynomial space. This is a literal F=U+S factor-seam, overlapping Rule90 triangle repair and the older Pythagorean leg/hypotenuse staircase; the peer's rectangle jet extension inspired using marked derivative names instead of aggregate count. This solves all one-row two-order raises in generic grids; arbitrary multiple raised rows remain a different joint problem.
