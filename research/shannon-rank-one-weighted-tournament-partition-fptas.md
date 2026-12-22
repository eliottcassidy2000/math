# Rank-one weighted tournament repair: PARTITION hardness and a one-heavy-vertex FPTAS

Extends [Gauss's rank-one score approximation](https://github.com/eliottcassidy2000/math/commit/135849af5a1bff9782225e99b10b8a4525f6f93b) and the [unit-weight complete signed-board complexity boundary](https://github.com/eliottcassidy2000/math/commit/afa88740b46c1488b0d6ee3cca45348f37f5b00a). All pair weights are w_i w_j for positive masses. The goal is maximum saved directed mark weight (or maximum total agreement when equality marks are present).

## Weak NP-completeness on tournaments alone

Let W=sum w_i, D_i=sum of masses of outneighbors. If S consists of zero bits (the source shore), its reward is
F(S)=sum_(i in S)w_i(D_i+w_i/2) - (sum_S w_i)^2/2.
Integer masses therefore admit the standard mass-indexed knapsack DP in O(n W) arithmetic operations; the problem is not strongly NP-hard unless P=NP.

Nevertheless the decision problem is NP-complete for binary-encoded positive integer masses. Reduce [PARTITION](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/Karp.pdf) as follows. Scale all item weights by four, call their sum A. Orient their tournament arbitrarily, and compute their internal weighted outdegrees d_i. Set delta_i=A/2-d_i-w_i/2. Add a buffer of mass |delta_i| if nonzero. For delta_i>0 the buffer will be fixed on the target (bit1) shore, with arc i->buffer; for every other item j orient buffer->j. For delta_i<0 it will be fixed on the source (bit0) shore, with arc buffer->i; for all other items j orient j->buffer. Thus a buffer affects only its own item's marginal reward: w_i delta_i if selected, plus a fixed constant in the negative case.

To force the buffer states with *only rank-one weights*, add two anchor vertices L,R of equal mass M=4B+1 where B is the total mass of all items and buffers. Orient L->R. For each item i orient L->i->R; this contributes M w_i regardless of item status when the anchors have opposite correct bits. For a target buffer orient both anchors into it, for a source buffer orient it into both anchors. Orient buffer-buffer pairs arbitrarily.

Any assignment not placing L on the source and R on the target loses the M² anchor reward. All other pair rewards together are <=2MB+B²/2<M², so every optimizer has the correct anchor bits. A wrongly placed buffer of mass b loses M b; changing it can sacrifice at most B b to all other nonanchor edges, so every buffer is forced. Items remain neutral with respect to the anchors. Consequently, with x the sum of the selected item masses,
F_total(S)=C+A x/2-x²/2=C+A²/8-(x-A/2)²/2,
where C is computed directly with no selected items and the forced anchor/buffer states. The threshold C+A²/8 is attained iff the original items partition equally. All masses have polynomial binary length and the vertex count is <=2n+2. The decision problem belongs to NP by a direct cut witness.

Independent exhaustive replay on item lists (1,2,3), (1,2,4), (2,3,4,5), (2,6,7,9) gives optimum/threshold respectively 39345/39345, 54849/54851, 253325/253325, 806245/806253; every optimizer obeys the anchor pins. These were exact integer subset enumerations, not floating point approximations.

## Fully polynomial approximation: branch on only ONE heavy vertex

The loss-bound PTAS can be upgraded to an FPTAS with no exponential heavy-bank enumeration. Choose the largest mass m and leave it exact. Let R=W-m>0. Round every other mass downward to a multiple of Delta=epsilon R/(8n); some may become zero. Let T=sum_(i<j)w_i w_j be all pair weight. The total deleted mass is <=epsilon R/8, and the total deleted pair weight is at most W epsilon R/8. But sum w_i²<=mW, hence T>=(W²-mW)/2=WR/2. The lost weight is at most epsilon T/4. Under a fair independent binary assignment the expected directed reward is T/4. So the optimum is >=T/4 and rounding loses at most epsilon times the optimum, uniformly over EVERY cut.

Condition on the exact largest-mass vertex's binary status (two cases). All other rounded masses expressed in units of Delta sum to <=8n/epsilon. Weighted outdegrees are evaluated in this rounded board, and the conditioned score-formula DP on those integer masses gives its exact optimum. Returning the assignment in the original board cannot lose any more reward because all pair weights were rounded downward. Complexity O(n²/epsilon) arithmetic steps and polynomial input-bit overhead, versus exponential enumeration of approximately 1/sqrt(epsilon) heavy vertices.

## Equality clique partition

For a rank-one complete signed board whose zero graph is a clique partition, let x_j and W_j be selected/total mass in block j, x=sum x_j, and s_i=w_i(D_i^+-D_i^-), with weighted nonzero neighbor masses in D_i^±. Twice the reward relative to the all-equal zero baseline is
x(W-x)+sum_S s_i-3 sum_j x_j(W_j-x_j).
For integer masses, a mass-indexed score DP within each block and a second count DP across blocks solve this exactly in pseudo-polynomial time. Conditioning the one largest mass as above merely shifts the block and overall mass indices by its fixed contribution. Therefore the same rounding gives an FPTAS for **maximum total agreement**: the uniform random assignment agrees on 1/4 of nonzero weight and 1/2 of zero weight, so optimum agreement>=T/4. This is not a multiplicative approximation to minimum mismatch or to gain above the all-equal baseline, which can be zero. It does not apply to general zero graphs or prove anything about pi.

## Three archival routes
- [Even-path Chan–Pak attachment cut](https://github.com/eliottcassidy2000/math/commit/61bf3da9fa9a2027c2aac842e1768f36a9000ae4): exact attachment responses depend on a named weighted cut. The source and sink anchors now tune individual weights while hiding the partition only in a total-mass term.
- [Arbitrary light-bank guard saturation](https://github.com/eliottcassidy2000/math/commit/5700c8c9ac6f41a521d9f81b7fcada1f5253f101): total light weight, rather than light vertex count, determines the relevant error budget. Here only one heavy vertex stays exact.
- [March score strata and subset DP](https://github.com/eliottcassidy2000/math/commit/056e294e95d0780ea35d041c581c63712823f9ee): score data and exact combinatorial DP are distinct observers. The weighted tournament objective compresses to mass and score, which is still weakly NP-complete, but controlled rounding yields a polynomial-size exact DP for the approximant.
