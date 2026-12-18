# Three-chart gluing: the obstruction invisible on every pair

The [two-chart marked-polynomial seam](https://github.com/eliottcassidy2000/math/blob/69408cadf822e413f1efbef0939299dcc872edd2/research/absolute-shtuka-marked-polynomial-gluing-smith-seam.md) computes S/(P,Q) over a DVR. Keeping even the exact Smith group on *each pair* does not suffice around the triangle. The missing condition is an explicit Tor group.

## Triple gluing theorem

Let S=R[T] for a DVR R, and let P,Q,H be monic root polynomials of three disjoint finite marked sets in R. Write C_pair for triples of chart polynomials agreeing on every pair, and C_global for triples coming from S/(PQH). In A=S/(H), put I=PA, J=QA. Then

    C_pair / C_global ≅ (I∩J)/(IJ) ≅ Tor₁^A(A/I,A/J).

First glue the P and Q charts to f modulo PQ. Subtract f from the H chart. Pairwise compatibility says that the discrepancy belongs to I∩J. Changing the lift f shifts it by IJ, and its class vanishes exactly when a simultaneous integral interpolant exists. Every intersection class is realized by taking both first charts zero and the third equal to the discrepancy. The maps commute with semilinear coefficient Frobenius whenever it preserves the charts.

**Smith recipe:** the obstruction is R-dual into Frac(R)/R to S/(P,Q,H), so they have the same elementary divisors. Multiplication by P identifies (I∩J)/IJ with ker(P:A/QA→A/QA); P acts injectively on A since P,H have disjoint roots over Frac(R). On A/QA use the pairing (u,v) ↦ topcoeff(Q^(-1)uv mod H) mod R. The top-coefficient pairing on A is unimodular: its monomial matrix has ones on the anti-diagonal and zeros before it. Since Q is invertible over the fraction field, the displayed linking pairing is well defined and perfect: integrality against all A is equivalent to Q-divisibility in A. Multiplication by P is self-adjoint, so its kernel is the annihilator of its image, namely the dual of S/(P,Q,H). Compute one rectangular Smith matrix with columns of multiplication by P and Q on A; the three abstract pairwise groups do not determine that matrix.

## Six named points, same pairwise groups, different triple cost

Over the 2-adic integers, compare these boards in chart order:

    (0,32) | (4,16) | (8,48)
    (0,32) | (4,48) | (8,16).

They match label by label modulo 16. The fifteen named pair valuations match in lexicographic order:
    5,2,4,3,4,2,4,3,4,2,2,2,3,5,3.
Their pairwise Smith exponent pairs (PQ, PH, QH) are identically (2,10), (3,11), (2,10). On H the concatenated matrices [P,Q] are

    [-384, -9216,  -320, -13824]     [-128,  1024,  64, 3584]
    [  24,   960,    36,   1696]     [  -8,  -320, -28, -608].

Both have minimum entry valuation 2. The minimum two-column determinant valuation is 11 versus 12. Hence the obstruction groups are Z/4 ⊕ Z/512 versus Z/4 ⊕ Z/1024: 9 compared to 10 extra divisibility bits guarantee simultaneous gluing. To replay, for H roots a,b and another chart roots c,d put u=cd−ab, w=a+b−c−d. The two columns are (u,w), (−ab·w,u+(a+b)w). The same formula independently gives every pairwise group.

Three archive bridges: the [modular wedge center](https://github.com/eliottcassidy2000/math/commit/780644c8974db7d48b3ed42433d7382dfd4565c8) distinguishes the Smith order from its named position; the [fixed-span Rule 90 decoder](https://github.com/eliottcassidy2000/math/commit/779d0434ed9596bf0d411fdc7f779c1a11b26990) shows why quotienting by a compatibility relation differs from erasing coordinates; and the [marked Collatz overlap compiler](https://github.com/eliottcassidy2000/math/commit/07ee0f9dd0d2168a3dcc6de84f00ad740ada97e8) requires one compatible continuation rather than independently optimal pairwise choices. Here the missing compatibility has an exact local module. This is not an identification with the global absolute shtuka or a bound on archimedean height.
