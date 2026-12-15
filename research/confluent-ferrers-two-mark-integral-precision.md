# Two nearby Hasse marks: an exact integral precision polygon

[Heraclitus's Ferrers-packet calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bfc7ad1f38045594ec91cdf5cd5a847f7bcc51e4/sources/heraclitus-project11-ferrers-confluent-rank-and-diagonal-charts-20261215.md) computes field rank for ordered Hasse reads. In one dimension, two nearby centers already show what rank misses when the same reads are considered over a discrete valuation ring. This is an integral model of the coefficient reads, not an assertion that the Lean arithmetic object has these particular marks or valuations.

## The two-mark theorem

Work over a discrete valuation ring with uniformizer pi and residue characteristic p. Let t be nonzero of valuation h. From polynomials of degree < a+b take the first a Hasse coefficients at one mark and the first b at the other, the marks differing by t. If a >= b >= 1 and p > a+b-1, the Smith exponents are

    0 (a times), h(a-b+1), h(a-b+3), ..., h(a+b-1).

Consequently over the quotient by pi^s the number of attainable report vectors is q^R(s), where q is the finite residue cardinality and

    R(s) = a*s + sum_(k=1)^b max(0, s - h(a-b+2*k-1)).

Thus full fraction-field rank does not mean the marks furnish a full independent digit bank at any finite precision. The exponents concern simultaneous reports, not just the valuation of the determinant.

## Proof

Translate the first mark to zero, an integral unimodular change of polynomial coordinates. Its reads split off an identity of size a. Eliminate those columns from the other reads; the remaining b-by-b matrix has entries

    M[r,j] = binom(a+j,r) t^(a+j-r), 0 <= r,j < b.

Any k-minor factors as t to the power ka + sum(j) - sum(r) times the corresponding binomial determinant. This power is at least k(a-b+k), since the smallest k column indices are 0 through k-1 and the largest k row indices are b-k through b-1. To attain the bound, use exactly those rows and columns. Put r0=b-k, n_j=a+j. Scale row i by (r0+i)! and divide column j by the falling factorial (n_j)_(r0); all these scalings are units because n_j <= a+b-1 < p. The residual matrix is the evaluation of the monic polynomial (x)_(i) at x=n_j-r0 for i=0,...,k-1. Its determinant is a Vandermonde on k consecutive values and a unit for the same reason. Therefore the minimum valuation on k-minors is h*k*(a-b+k). Taking successive differences gives the claimed exponents.

## Small-characteristic failure

For a=b=2 in a characteristic-zero DVR above 2, the residual matrix is

    [ t^2   t^3 ]
    [ 2t   3t^2 ].

Its determinant is t^4, while the smallest entry valuation is min(2h,h+v(2)). In Z_2 with t=2, the two positive exponents are (2,2), not (1,3). The determinant alone sees no difference. In fact ambient ramification changes the collision threshold through v(2), even when the separation h stays fixed. This is a concrete restriction on any attempt to translate a field-rank staircase directly into an integral precision budget.

## Replay recipe and scope

Enumerate all pairs of equal-size subsets of row and column indices of the displayed M, then take the minimum valuation of their determinants for each size. This was checked for 120 tuples with 1 <= b <= min(a,5), a <= 6, p in {11,13,17} satisfying p>a+b-1, and h in {1,2}. Direct substitution checks the binary counterexample. The next distinction is whether the source's actual admissible marks give unit separations, a controlled collision tree, or a genuinely different mixed-digit lattice. No gluing or absolute-shtuka construction follows from the two-mark formula.
