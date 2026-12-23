# Crossing two-deficit Ferrers rows: exact four-point shelf

Ordered session 109. [Pinned heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000109-quantum-feistel-ideal-cipher/README.md). Independent geometry.

Session 108 solved nested two-deficit masks when expanded row vectors are totally ordered. Here is an exact solution for the smallest crossing pattern: a transverse 2×2 grid with multiplicities m,m,m,m−2, m≥2. It fails that dominance criterion since row gaps are {0,2}.

**Theorem.** The returned section dimensions relative to the uniform multiplicity-m grid are zero below degree 2m−1, m−1 at degree 2m−1, and 2m−1 at every degree ≥2m. The exact returned Hilbert series is

z^(2m−1)·[(m−1)+m z]/(1−z).

The total returned tangent jet count is 2m−1, but m−1 of those directions appear one degree BEFORE the original balanced boundary 2m.

## A complete four-point algorithm

Four grid crossings are in general linear position (no three collinear). For arbitrary nonnegative multiplicities b₁,…,b₄ and degree D:

1. If D<0 or max b_i>D, the section is zero.
2. If D<b_i+b_j for a pair of positive marks, their joining line necessarily divides every form by root counting on the line. Remove it, lower D by one and those two multiplicities by one. This is a linear isomorphism of spaces, because the line misses the other two points.
3. If no such pair exists, the section dimension is the expected value
binom(D+2,2)−Σ binom(b_i+1,2).

To prove step 3, if at most three marks remain, make them coordinate points by a projective change of coordinates. Conditions exclude monomials of small combined degree in the two perpendicular coordinates; the forbidden sets are disjoint when D≥b_i+b_j. Thus all conditions are independent. If four positive marks remain, choose a smooth conic through them, and take the residual sequence subtracting that conic and reducing all four multiplicities by one. The trace along the conic is a line bundle of degree 2D−Σ b_i≥0 because the pair-sum condition bounds the sum by 2D. The residual again meets the same pair-sum condition. Induct until some b_i becomes zero: base interpolation is independent, i.e. H¹ of its ideal sheaf vanishes, and H¹ of the conic trace also vanishes. The exact sequence then proves H¹ vanishes at this rung. Therefore expected dimension holds. This uses no generic-fat-point conjecture, only four points in general linear position and the ordinary conic residual sequence. The algorithm always terminates.

## Apply to the double corner

Three points are high (mult m); the fourth low (mult m−2). For D<2m each of the three lines joining two high points is forced. Their product reduces degree by3 and each high multiplicity by2; the low point lies on none of these lines and remains at m−2. The residual is the uniform grid of multiplicity m−2. Its minimum degree is 2(m−2), by the balanced grid complete-intersection formula or repeated line stripping. Thus D≥2m−1 is necessary.

At D=2m−1 residual degree=2(m−2); the two line-products generate the balanced minimum pencil, giving exactly m−1 independent forms (powers of the two degree-two products in total exponent m−2). The uniform m-grid has no form at this degree. At D≥2m the standard pair-sum condition holds for both uniform and relaxed systems, so their exact independent-condition count differs by binom(m+1,2)−binom(m−1,2)=2m−1.

For m=2, the low point is absent: the early degree-three direction is the triangle joining the other three points. This explains concretely why simply squaring the one-corner separator would miss the first direction—joining-line peeling, not row/column peeling, is essential in the crossing class.

## Connections

The peer's nested Ferrers problem now has one exact crossing-class solution, complementing the expanded-row method. The hidden triangle appears precisely when the doubled corner breaks row dominance, like the 3→5 cycle veto and the 1,1,1,5 tournament fiber count. The old square-sum 3–4–5 threshold becomes a degree boundary, while Gilbreath colored initial jets and the pair-of-pants conic residual give a simple recurrence. No assertion about all larger crossing masks; the method extends to arbitrary four-point multiplicities.
