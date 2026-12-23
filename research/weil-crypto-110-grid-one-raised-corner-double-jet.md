# Exact double-jet cost at one raised corner on ANY grid

Session 110. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000110-quantum-secure-luby-rackoff/README.md). Independent algebraic geometry.

A second crossed two-deficit Ferrers pattern is now solved at all degrees and every transverse a×b grid: all points have multiplicity r=m−2 except one corner, which is raised to r+2=m. For a≥b, let A,B be the line-products of degrees a,b and d_j=rb+j(a−b), j=0,…,r. The pure-grid ideal is I^r=(A,B)^r. The extra penalty for imposing the two higher orders at the corner, as a graded dimension series, is exactly

**[(1+z) Σ_{j=0}^r z^{d_j}+z^(rb+1)]/(1−z).**

This is the opposite extreme to the previous single lowered double-deficit corner. It is not included in the expanded dominance class when both grid sides are ≥2.

## Proof

At the marked crossing choose an affine chart with nonvanishing homogenizing linear form. A,B in that chart are regular local coordinates (their linear parts are independent, since one row and one column meet transversely). The extra condition is to annihilate the local jets of order r and r+1, namely in m_P^r/m_P^(r+2).

At degree D, every element of the pure-grid ideal is a sum of generators A^j B^(r−j) times homogeneous forms of degree ℓ_j=D−d_j, absent if negative. The pure-grid ideal power and saturation follow from the complete intersection (or the row/column peeling proof in 108).

After dehomogenization:
* ℓ_j=0 allows a constant coefficient, hence exactly the named order-r monomial A^j B^(r−j);
* ℓ_j≥1 allows arbitrary constant and first-order coefficients at the corner, since affine linear forms span the first-order jet space in A,B coordinates. Thus it contributes the leading monomial and both adjacent order-(r+1) monomials, obtained by multiplying by A or B modulo order r+2.

There are no further contributions. All these local monomials are independent except for the explicit adjacencies between two neighboring generator indices. Leading monomials are of order r and cannot mix with the next layer. Let N_0(D)=#{j:d_j≤D}, N_1(D)=#{j:d_j≤D−1}. Since d_j nondecreasing, the eligible j for the second layer are an initial interval; their two adjacent child sets have union of cardinality N_1+1 if nonempty, zero otherwise.

Therefore exact penalty rank at D is N_0(D)+N_1(D)+1[N_1(D)>0]. Summing over degrees proves the formula. Total eventual penalty 2r+3 is the correct length difference binom(r+3,2)−binom(r+1,2).

## Example and the opposite double-corner spectrum

For a=7,b=3,r=2, base generators enter at degrees 6,10,14. The imposed jet checks enter: one at degree6, two at7, one at10, one at11, one at14, one at15. This is a seven-check budget, not a generic 2r+3 penalty at the starting degree.

For balanced 2×2 and r=m−2, all d_j=2m−4. The penalty is m−1 at that degree and 2m−1 at every higher degree. Thus the first nonzero section at raised-corner multiplicity m occurs at degree2m−3 for m≥3, of dimension m−2, as also follows from the forced triangle joining the high corner to the other three. Relative to the full m-grid the returned dimensions are m−2,3m−3,5m−3,6m−3 at degrees 2m−3,2m−2,2m−1,2m and onward respectively. This verifies the second crossing Ferrers orientation in the smallest 2×2 case.

## Structural connections

The peer's single-deficit rectangle returns m tangent branches; here adding two orders joins adjacent branches and counts their union exactly. This is the user's overlapping Rule90/Sierpiński stencil, except union rank rather than XOR, in the literal local regular parameters A,B. It also relates Zeckendorf Ferrers entrances and the tournament staircase 1,1,1,5 named-degree register to a complete-intersection generator shelf. No generic interpolation conjecture invoked.
