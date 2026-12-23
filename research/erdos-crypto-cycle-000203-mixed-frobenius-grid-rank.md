# The exact rank tariff of mixed Frobenius labels on a grid

Cycle 47/223. [Source 203](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000203-tanner-codes-constant-rate) uses a Frobenius twist on an expanding graph. The following is the complete opposite calibration: a fixed full grid, with arbitrary mixtures of Frobenius labels. It is pure finite polynomial interpolation, not a Tanner-code construction.

## Theorem
Let q=p^e and use F_q^2. Require all rows (y varying) to be evaluations of polynomials of degree <b, 1≤b≤q. For each column y choose any allowed exponent set I_y⊂{0,...,q−1}, and require its x-polynomial to lie in span{x^k:k∈I_y}. Write n_k=#{y:k∉I_y}. Then the simultaneous solution space has exact dimension

    Σ_(k=0)^(q−1) max(0,b−n_k).

In particular the dimension depends only on the counts of named forbidden degrees, not their column placement.

For q=h² (h a prime power), let a be the column degree cap, and choose s columns to have label x^h rather than x. Put a=t h+r, 0≤r<h. The two degree sets intersect in exactly
`J=t²+2min(t,r)+[t<r]`
indices. The simultaneous dimension is
`ab−(a−J) min(s,q−s,b,q−b)`.
Thus a balanced mixture can be strictly WORSE than a uniform twist on the same grid. At q=64,a=b=24, J=9; all-uniform dimension 576, any mixture with 24≤s≤40 dimension 216. The exact loss is 360 dimensions. This distinguishes the expanding graph's helpful global twist from a change of names at different grid columns.

## Proof
Evaluation at all q field points is a linear isomorphism on polynomials of degree <q, by the root bound. Expand the whole array uniquely in x as Σ_k x^k P_k(y). Row conditions assert P_k belongs to the degree-<b evaluation space (change from values at x to unique polynomial coefficients is an invertible linear transform). Column conditions assert P_k(y)=0 at exactly those prescribed y with k∉I_y, with no coupling to other k. Distinct zeros prescribe independent constraints up to degree bound: P_k is divisible by the monic product of their linear factors, hence has dimension max(0,b−n_k). Sum over k.

On F_(h²), t↦t^h is an involutive automorphism. The degree exponent index k=u h+v maps under multiplication by h modulo q−1 to v h+u, preserving 0 and q−1 separately. Thus the uniform twist swaps digits of k (including both extreme exponents), not polynomial coefficient values. The exponent set {k<a} consists of t full digit rows plus r positions of the next row. Its transpose intersection has t×t square, two boundary strips of length min(t,r), and corner iff t<r. This proves J.

There are J modes allowed at every column; a−J allowed only in the untwisted columns; a−J only in the twisted columns. All others are forbidden everywhere. The general formula gives bJ+(a−J)(max(0,b−s)+max(0,b−(q−s))). Rearrange to the claimed minimum-of-four expression. For arbitrary powers p^j in any field extension, the exponent permutation is cyclic rotation of base-p digits (fixing the extremes), so the general formula also handles any distribution of multiple distinct twists.

## Independent finite checks
1,228 direct Gaussian eliminations on raw row and column coefficient variables over F4 and F9, all caps a,b; all 16 label masks at F4 and 12 random masks per cap pair at F9. Equations equate each actual crossing value using x or x^h on the column. All agree with the theorem, including full-degree caps and both all-uniform masks. The all-order proof uses only evaluation and root counts.

## Three historical joins
- [September Collatz digit chains and exact rotation corrections](https://github.com/eliottcassidy2000/math/commit/246ccb871fdd758b81bd2002dba09ec60799b470): distinguish a literal digit rotation register from the integer dynamics; here exponent rotation is exact.
- [Periodic Frobenius lift through marked clocks](https://github.com/eliottcassidy2000/math/commit/6aefbd1f0efbced03e6ce58b384f17df17f454b2): keep the actual local Frobenius marking, not just the global period. In this grid it is the budget of forbidden exponent positions.
- [October rank staircase in graceful upper-tail fibers](https://github.com/eliottcassidy2000/math/commit/2096dfa73301b777f740c8b03595a55f3b7b4139): tight suffix dimension constraints are enhanced here to an explicit piecewise-linear rank staircase.
Peer Cauchy's projective product-vanishing threshold highlights actual named exponent support instead of just total multiplicity. This result describes exactly why mixed local labels can lower rank on a grid; it does not contradict or extend the expanding-graph theorem, establish graceful trees, or prove a new code family.
