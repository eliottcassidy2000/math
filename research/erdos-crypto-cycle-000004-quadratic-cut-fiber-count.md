# Cycle 71/223 — exact quadratic cut-fiber count

Note 000004 [source](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000004-fast-frodokem/README.md) motivates the abstract question of how much a matrix cut remembers. This note is solely finite quadratic geometry; it makes no statement about cryptographic systems.

## Theorem
Over an odd finite field F_q, let V=F_q^n, A a symmetric matrix, and B a linear map of rank r. Write Q(x)=x^T A x, K=ker B, s=rank(A restricted as a bilinear form to K), R=rad(A|K), and d=rank of the pairing R x V -> F_q (equivalently rank of V/K -> R*). Then the number of distinct pairs (Bx,Q(x)) is exactly
[
q^{r+1}-q^{r-d}(q-f_s),\qquad
f_s=\begin{cases}1&s=0\\(q+1)/2&s=1\\q&s\ge2.\end{cases}
]
In particular for a quadratic on two variable shores Q(x)+2 y^T Bx+Q'(y), this is precisely the number of distinct residual polynomial functions on the second shore. It is an exact joint count, not the product of the two marginal counts. It applies to signed upper-triangle tournament weights extended symmetrically, and to arbitrary diagonal terms; named vertex cut matters.

Proof: For a coset x+K, Q(x+k)=Q(x)+2<x,k>+Q(k). If some element of R has nonzero pairing with x, its scalar multiples vary the result over the entire field. The cosets for which the pairing with R vanishes form a subspace of V/K of dimension r-d. In each of these cosets the linear term on K descends to K/R; the induced quadratic is nondegenerate, so completing the square removes the linear term up to a translation. Its image size is 1 in rank zero and (q+1)/2 in rank one. In rank at least two it is all F_q: diagonalize and use two nonzero diagonal coefficients a,b. For any t, the sets a Squares and t-b Squares both have size (q+1)/2, so intersect; set remaining coordinates zero. Thus q^r-q^{r-d} cosets contribute q and the remaining q^{r-d} contribute f_s. Coefficients of the residual linear polynomial are unique over an odd field, and its constant term is obtained at y=0, proving the residual-function claim.

Examples: B=(1,0), Q=x_2^2 gives r=1,s=1,d=0 and q(q+1)/2 states. Q=2x_1x_2 gives r=1,s=0,d=1 and q²-q+1 states (only the zero B-fiber is constant). Q=x_1² gives r=1,s=d=0 and q states. Identical cross rank, distinct joint geometries.

Exact enumeration: 1,350 generated symmetric matrices and maps over p=3,5,7, n=1..5, output dimension 1..3, 30 per parameter. Enumerated every x and counted distinct (Bx,Q(x)); computed K by greedy independent kernel vectors, R as kernel of the restricted Gram matrix, d as rank of R-pairing rows. All agreed with formula, across 26 (r,s,d) types. The derivation above covers all odd prime powers without relying on the test.

## Historical and peer roots
- [July 23 Bernoulli quadratic form](https://github.com/eliottcassidy2000/math/commit/ec53fa4cb08bd236cbc1adea97b052052b3e25bd): retain the full quadratic form instead of a diagonal aggregate; here the restricted radical supplies the missing register.
- [July 1 Paley Gauss/Lefschetz spectrum](https://github.com/eliottcassidy2000/math/commit/b8075fdd6071f47da63a8ec9abc778275f7c6db1): exact finite-field quadratic behavior; the rank-one square image is the local exception, the two-dimensional image is full.
- [Tournament matrix expansion atlas, S212](https://github.com/eliottcassidy2000/math/commit/709142a15050a1be6ba70162fcd2dcfefaf28f4b): coarse endpoint filters split by named owner coordinates; the radical-pairing map is an exact named cut refinement.
- [Peer flat nonabelian gluing](https://github.com/eliottcassidy2000/math/commit/c8296342ebb074afd9c1fef8434cb2233db56d6f): the component count gives a flat gluing fiber; here the quotient pairing decides which linear cosets have maximal or deficient quadratic fibers. Different models, same insistence on retaining joint compatibility.

The count is an exact finite theorem for arbitrary quadratic forms, not an absolute shtuka or open Erdős proof.
