# Fixed anchored mixed theta bank and stability on anchor fibers
2026-12-22. Followup to the exact m adaptive probe result; Littlewood's strictly positive extension independently handles direct paths without determinant-zero tuning. Here m>=2 and N=m-1. The anchor bank is stipulated: first measure all N cosines to a selected phase U_1=1. Additional fixed intensity queries use any preselected real weight vectors (positive weights suffice); pair isolates are available for the anchor bank in the all-nondirect theta model.

**Theorem.** Exactly N-1 additional fixed mixed intensity evaluations are necessary and sufficient, uniformly over all anchor fibers. Thus the anchored fixed budget is 2m-3, versus m fully adaptive for m>=3, versus binom(m,2) fixed *pair-only*. This does not assert optimality among unrestricted fixed mass measurements.

## Two signed disjoint supports, one covering obstruction
After fixing anchor cosines c_i, put s_i=sqrt(1-c_i²), for i=2,...,m. Competing sine vectors x,y have |x_i|=|y_i|=s_i. Their distinct Gram matrices are equivalent to y not equal to ±x. On active coordinates divide into A where y=x and B where y=-x; both are nonempty. The intensity difference after subtracting the identical real square is
(w dot x)^2-(w dot y)^2 =4(w_A dot x_A)(w_B dot x_B).
In particular a mixed row is blind iff one of its two signed support sums vanishes.

**Upper.** Choose N-1 positive rows with every square minor nonzero, e.g. w_{ji}=t_j^(i-1) for i=1,...,N, distinct positive t_j; any nonzero polynomial using a distinct a exponents has at most a-1 positive roots by Descartes' rule (or induction via Rolle after factoring its least power). Include any fixed positive weight on the anchor. For support A of size a, at most a-1 rows can kill w_A dot x_A; B can kill at most b-1, a+b<=N. Therefore their blind rows cannot cover N-1 rows. All sign assignments up to global reflection are distinguished. All coefficient choices predetermined; no phase-dependent reciprocal tuning needed.

**Lower.** Suppose q<=N-2 additional rows. Take A a singleton, with x_A nonzero. On its N-1 complementary columns B the q-row matrix has a nonzero null vector x_B. Scale its coordinates into [-1,1]; choose c_i=sqrt(1-x_i²), which is a legitimate shared anchor tape. Then every additional row sees the same intensity for x=(x_A,x_B) and y=(x_A,-x_B), but their marked pair cosines differ (a nonzero cross-product). This handles arbitrary real coefficients, zeros included. N=1 needs no extra read.

## Stable separation on a fixed anchor fiber
Normalize the bank so weights lie in a prescribed bounded range. Let delta>0 be the minimum least singular value of all its nonempty square submatrices. For any support A size a, at most a-1 rows have |w_A dot x_A|<delta||x_A||_2/sqrt(a); otherwise their a selected values have norm less than delta||x_A||, contradicting the smallest singular value. Similarly for B. Thus some row separates a pair of completions by at least 4delta² ||x_A||_2||x_B||_2/sqrt(ab). If every nonzero sine magnitude >=eta, the bound is >=4delta² eta². Without any lower amplitude bound, it still gives >= (2delta²/sqrt(ab)) times the sup norm of the Gram difference: the latter equals 2 max_{A}|x_i| max_{B}|x_j|. This is a deterministic fiberwise quantitative stability result, not a global noisy-anchor reconstruction guarantee.

## Archive links
- [Moment-curve hyperplane packing](https://github.com/eliottcassidy2000/math/commit/ac5fb9058c246c869232e6a3c44914d52a32c4a4): degree bounds on a single uniform moment-curve bank stop an entire hyperplane from absorbing too many marked sites.
- [Fifth-grid Lonely Runner disjoint witnesses](https://github.com/eliottcassidy2000/math/commit/f87a4fc466c29caf0e2e92e00957aeeca18e68f0): coverage must hit actual disjoint supports; here an unread pair of support factors gives a literal collision.
- [Boxeph NC2 transitivity Vandermonde](https://github.com/eliottcassidy2000/math/commit/c4e07d4d49ff4f6cbc43917f90294125431fc9ae): nonzero determinant is the retained information; the moment bank chooses distinct positive nodes to prevent confluence of all generalized minors.

## Scope
Physical determinant implementation as in [mixed theta budget](https://github.com/eliottcassidy2000/math/commit/63368df8c01a0e86709e30d5a17b21ac13895c44), with known phase-independent terms and tunable coefficients. The unrestricted fixed bank may beat the anchored one; no general lower bound 2m-3 is claimed. Littlewood's strictly positive adaptive circle-closure result is compatible and stronger on physical positivity.
