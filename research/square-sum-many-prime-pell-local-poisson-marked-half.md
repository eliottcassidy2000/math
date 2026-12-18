# A local Poisson law in one marked half of the many-prime Pell clock

This complements the [four-label moment estimate](https://github.com/eliottcassidy2000/math/commit/f6b67fce6ef7598758bc1aa546c07e5780efc238) and [recursive maximal-gap bound](https://github.com/eliottcassidy2000/math/commit/0be3ac790d5d4783fccb02a4bd20182f94cb6ff4). Their global upper bounds do not identify the microscopic distribution. There is a local law for the bank with fixed baseline sign and first prime sign +. It is an anchored half-cube, not a Poisson claim for the whole paired bank, and it uses the same sequential limit (first prime cutoff to infinity for each r, then r growing).

Put n=r-1 and M=2^n. Rescale the log-unit circle to length one. The marked phases are v·theta modulo one, v=(1,s_1,...,s_n), s_i=±1, with independent Haar theta under the [fixed-r Hecke limit](https://github.com/eliottcassidy2000/math/commit/68b88ebc504e7328ab3f78e8b1446e05c49c2983). A common deterministic baseline translate has no effect. For any finite collection of disjoint bounded intervals J_1,...,J_l in the line, place them near any fixed circle mark x at scale 1/M. Their phase counts converge jointly to independent Poisson random variables of respective means |J_i|. The fixed mark may vary deterministically with r, as all bounds are uniform in location.

## Rank-deficient Boolean frames cost an exponential factor

For any fixed k, consider k distinct row vectors of the form v and arrange them into a k×(n+1) matrix. A given rank-d column span V is the span of a subset of the finite k-dimensional Boolean cube, so there are only finitely many possible spans, with a bound depending on k alone. Projection to a suitable d coordinates is injective on V; hence V contains at most 2^d Boolean columns.

If equality holds, each omitted coordinate is a linear form on the d chosen coordinates mapping *every* sign pattern to ±1. Such a form is ± one coordinate: if its coefficients are c_i, the constant square has Fourier coefficients 2 c_i c_j at all pair characters, so at most one c_i is nonzero and its absolute value is one. Consequently if d<k one row is equal to or the negative of another row, on every column in the matrix. The first all-ones column forces equality, contrary to distinct rows. Thus there are at most 2^d-1 choices per free column. For fixed k and d<k the number of distinct ordered tuples of rank d is O_k((2^d-1)^n).

## All factorial moments

Prescribe a mixed factorial moment of the microscopic counts, of total order k. Expanding it chooses k distinct rows, named by their intervals, since the intervals are disjoint. Full-rank tuples map the Haar torus onto a k-dimensional torus, so their events multiply exactly; their total contribution tends to the product of the target interval lengths raised to the corresponding orders. For a rank-d tuple choose d independent rows; the joint event of all k rows is bounded above by the event for those d rows, O_J(M^(-d)). Thus the entire rank-d contribution is at most

    O_(k,J)((2^d-1)^n / 2^(dn)) = O_(k,J)((1-2^(-d))^n),

which tends to zero. The mixed factorial-moment criterion proves the Poisson limit. Applied to the empty count on an interval of length λ/M this gives limiting void probability exp(-λ), so the first gap seen forward from a fixed deterministic mark has an exponential law in the rescaled half-bank. This is a fixed-λ statement; it does not establish a lower bound of order r2^(-r) for the largest gap.

The first all-ones column serves the same purpose as the reference vertex in the archive's XOR charts: it prevents hidden opposite rows from being mistaken for independent data. The full bank restores those opposite phases and the extra baseline translate, so some nearby windows are deterministically coupled. The marked half therefore gives an honest distribution rather than an independence assumption on the complete clock.
