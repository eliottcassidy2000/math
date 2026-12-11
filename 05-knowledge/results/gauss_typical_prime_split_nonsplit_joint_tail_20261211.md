# Exact joint extreme cost of the two carrier budgets

[Riemann's two-shore limit](https://github.com/eliottcassidy2000/math/commit/aa8a0b21174d00fa8c3ae4d4142d1a183246a556) keeps the split and nonsplit costs separate. Write (L,R) for the limiting budgets from p−1 and p+1, respectively. For each odd prime q independently, put a_q=log(q)/q on the left with probability 1/(q−1), on the right with the same probability, and on neither otherwise. In particular q=3 is always on one shore. The sum L+R is the one-budget law with [exact upper tail](https://github.com/eliottcassidy2000/math/commit/802501d420a5c6907e6139ed3d18627b193a6031).

**Joint theorem.** Uniformly in u,v≥0 with u+v→∞,

    −log P(L≥u, R≥v) ∼ C exp(u+v),

where C=exp(γ+(log 2)/2+sum_q log(q)/(q(q−1)))≈5.36102 is the same constant as for L+R. In particular, for each fixed v>0,

    −log P(R≥v | L≥u) ∼ C (exp(v)−1) exp(u).

Thus a large value on one shore drives the other toward zero in probability. For comparison, if the shores had independent marginal laws, the joint log cost would be of order exp(u)+exp(v), not exp(u+v).

## Upper and lower witnesses with the same constant

For the upper bound on probability, both inequalities force L+R≥S=u+v. The prior one-budget result gives the desired uniform lower bound on negative log probability.

For the other direction, put C_* = −log C. Fix η>0 and Y=exp(S−C_*+η), and force each odd prime q≤Y to be marked on a prescribed shore. The total available weight is S+η+o(1). The smaller of the two target weights is at most S/2. To allocate it, use only primes q between exp(sqrt(S)) and Y, accumulating their weights until the smaller target is met (use none if its target is zero). The sum available in that range is S−sqrt(S)+O(1), more than enough uniformly. The individual weights there are at most sqrt(S) exp(−sqrt(S)), so the overshoot is o(1). Put every other odd prime up to Y on the larger-demand shore. It gets the other target plus η−o(1). The unspecified tail can only help.

For any prescribed allocation the probability is exactly product_(3≤q≤Y) 1/(q−1); its negative logarithm is Y+o(Y) by the prime number theorem. This cost does not depend on the target proportion u/S. Let η↓0 to match the one-budget upper bound. The conditional result follows by subtracting the logarithmic asymptotics with (u,v) and (u,0).

Both one-shore marginals have no atoms by uniqueness of finite logarithmic prime subset sums and the product bound on the largest atom, just as for L+R. Hence these events are continuity sets for Riemann's joint limiting prime distribution, also within fixed eligible dyadic residue classes. The limits in the statement are taken after passing to that distribution; this is not a moving-threshold count on a finite prime interval.
