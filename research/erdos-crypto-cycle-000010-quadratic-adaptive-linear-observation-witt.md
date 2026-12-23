# Cycle 77/223 — sharp adaptive linear observation of a quadratic

The linear-read motif in [note 000010](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000010-single-framework/README.md) motivates the independent pure finite geometry below. No cryptographic security or implementation claim is made.

## Exact theorem over an odd finite field
An unknown point x ranges over F_q^n. A query returns one F_q-valued linear form, chosen adaptively from prior answers. The task is to determine the entire value of a known quadratic polynomial Q. Write the nondegenerate part in Witt coordinates, of rank r=2w+a, with w hyperbolic pairs and a anisotropic coordinates (a<=2). Let epsilon=1 if the linear part of Q is nonzero on the radical, zero otherwise. Then the optimal fixed-bank query count is r+epsilon. The optimal worst-case adaptive count is

- w+a+1 if epsilon=1;
- w+a+1 if epsilon=0 and w>=1;
- a if epsilon=0 and w=0.

Over F2, write the polar rank as 2w and epsilon=1 when Q is nonconstant on its polar radical. Fixed count is 2w+epsilon. Adaptive count is w+1 if w>=1 or epsilon=1, and zero otherwise.

### Upper bound
Over odd q, complete the square on the nondegenerate part, and retain one linear radical coordinate z when epsilon=1. The polynomial is, up to known constant, sum_i x_i y_i + A(u)+epsilon z in affine coordinates. Read w x_i and the a coordinates u; only one further adaptive linear query is needed, sum_i x_i y_i+epsilon z, skipping it when w=epsilon=0. Translations of the coordinates only add known constants to queries. Over F2 symplectic coordinates give sum_i (x_i y_i + b_i x_i + c_i y_i), with linear radical term if needed. Translating x_i,y_i absorbs b_i,c_i up to a known constant, and the same algorithm applies.

### Fixed lower bound
A fixed bank with kernel K must have Q(x+k)=Q(x) for every x,k. Polarize in x: K lies in the radical. On the radical, Q(x+k)-Q(x) is the radical linear functional (in F2, Q(k)-Q(0)). Hence the maximum invisible subspace has dimension n-r-epsilon, proving exact fixed count.

### Adaptive lower bound, odd q
A transcript is an affine flat x+U. For Q to be constant, U must be totally isotropic for the quadratic's polar form, and the linear derivative at x must vanish on U. Project to the nondegenerate part; dimension of the projection is <=w. The ignored radical can be quotiented out entirely. If epsilon=1, there is one essential radical coordinate, which cannot lie in U; thus U has dimension <=w, requiring at least (2w+a+1)-w=w+a+1 queries. If epsilon=0, work on dimension 2w+a. Each monochromatic flat has dimension <=w, so at least w+a queries are necessary.

For epsilon=0,w>=1 show w+a impossible. With this depth every leaf must be an affine flat of dimension exactly w, since all transcripts are defined by at most w+a linear equalities. After completing the square, its direction U is a maximal totally isotropic space and x belongs to U^perp. The induced quotient U^perp/U is anisotropic of dimension a.

- a=0: every maximal monochromatic flat has value 0, but Q has nonzero values.
- a=1: values on such flats are all 0 or in one fixed squareclass. The squareclass is independent of U, by the determinant squareclass of the Gram matrix after splitting w hyperbolic planes. The opposite nonzero squareclass is represented by Q because w>=1. Its points cannot lie on these leaves.
- a=2: a maximal monochromatic flat of value 0 must have x in U, since the quotient is anisotropic. Hence every such leaf contains the origin, but distinct hyperbolic basis vectors e,f are both zero points and cannot lie in the same totally isotropic space. They must be covered by separate leaves, which cannot both contain the origin.

This rules out depth w+a in all cases. For w=0, the dimension bound is already sharp. The finite-field anisotropic dimension bound follows from diagonalization: any three nonzero coefficients admit nontrivial zero, because two scaled sets of squares each have (q+1)/2 elements and hence their translated sets intersect.

### Adaptive lower bound, F2
For epsilon=1 the same flat dimension argument on the essential radical coordinate gives w+1. For epsilon=0 quotient the radical and translate the nondegenerate form to dot product x·y plus constant. If w>=1 and only w queries used, each constant leaf must have dimension exactly w, hence cardinality 2^w. But the sizes of the two level sets are 2^(2w-1)±2^(w-1), neither divisible by 2^w. Count directly: x=0 contributes 2^w points to zero, each other x has exactly 2^(w-1) choices of y for each value. Thus at least w+1 queries. This is an exact resource obstruction from the level geometry, not a generic counting bound.

## Small exact adaptive decision-tree replay
Enumerated all projective nonzero linear forms, and recursively minimized the worst child depth for each affine fiber, memoized by its point set. Checked F3 split rank2 depth2, anisotropic rank2 depth2, rank3 depth3, split rank4 depth3, nonsplit rank4 depth4, rank2 + essential radical depth2, rank2 + ignored radical depth2; F5 rank3 depth3; F2 split/nonsplit rank4 depth3 and rank2 + essential radical depth2. All eleven agree. E.g. F3 nonsplit rank4 needs all four fixed/adaptive forms; split rank4 saves one; dimension alone misses this distinction.

## Historical and peer links
- [July rank-two anisotropic determinant gate / Heegner residual](https://github.com/eliottcassidy2000/math/commit/3b6eb8d92d41a23cbd9703c136d32d69515411d7): the anisotropic residue now supplies a concrete adaptive reading obstruction.
- [October symplectic fifteen observation tariffs](https://github.com/eliottcassidy2000/math/commit/6b210cb04c3c6908296d9d943cb0d09faa0282c2): query budget and storage dimension diverge; here both are characterized in all finite ranks.
- [June odd-cycle grading versus packing vector](https://github.com/eliottcassidy2000/math/commit/081f8121bda64fbe7a558e1c705a1d1fe1d53d36): scalar observable is much smaller than its entire source register, but fixed read cost can still be full rank.
- Peer binary square-matrix product rank-stratum observation distinguishes exact defect read thresholds; our Witt index is an independent exact geometric reading threshold. Earlier [quadratic cut-fiber count](https://github.com/eliottcassidy2000/math/commit/b40634e74b9c18a829f5b801183511965bee3a8b) similarly retains the radical-pairing register.

This is a finite-field linear-query theorem (not unrestricted communication complexity, Chan–Pak or arithmetic tensor geometry proof).
