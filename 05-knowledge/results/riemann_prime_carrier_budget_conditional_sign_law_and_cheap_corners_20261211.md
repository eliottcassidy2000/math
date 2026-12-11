# Extreme total clock budgets keep a Rademacher split; cheap corners keep their marks

Let (L,R) be the [joint carrier-cost limit](riemann_moving_clock_joint_carrier_budget_law_20261211.md). Write w_l=log(l)/l for odd primes, B=L+R, D=L−R, and b0=w_3. A prime mark is occupied with probability rho_l=2/(l−1); conditional on occupancy its sign is an independent fair coin. The mark at 3 is always occupied. [Gauss's total tail](https://github.com/eliottcassidy2000/math/commit/802501d420a5c6907e6139ed3d18627b193a6031) gives -log Prob(B>=u) asymptotic to C exp(u), with C≈5.36102. Its [joint far-tail continuation](https://github.com/eliottcassidy2000/math/commit/473d5eaf89635eaeebe716ec3f39fa4fe10b05b4) gives the same coefficient at exp(u+v) for Prob(L>=u,R>=v). The conditional split contains additional information that those leading log costs do not retain.

## Large total: equal relative shares, nondegenerate absolute split

Condition on B>=u and let u tend to infinity. Then

    (B-u, D) -> (0, D_full) in distribution,
    D_full = sum_(l odd prime) w_l sigma_l,

where the sigma_l are independent fair signs, with no occupancies left in this limit. In particular the two shares of the total tend to 1/2, but their difference has nonzero limiting variance sum_l w_l^2≈0.6215. The contrast differs from conditioning on a large single carrier budget, which suppresses the other side.

For proof, remove any fixed prime l from the sum B. In Gauss's Laplace transform calculation this subtracts

    log(1+rho_l(exp(t w_l)-1)) = t w_l+O_l(1).

Chernoff with t=exp(u-C_*+w_l), where C_*=-log C, then gives an upper bound on the absent-mark tail with negative log at least (1-o(1)) C exp(u+w_l). Relative to the unconditioned total tail, the probability of that mark being absent tends to zero. A union bound does this for any fixed finite prime bank. Conditional signs remain independent and fair, since conditioning uses only occupancies. Uniformly in u, the conditional second moment of the signed tail past Y is at most sum_(l>Y) w_l^2, because cross terms vanish upon conditioning on all occupancies and all indicators are at most one. Let Y increase after taking the finite-bank limit. For every fixed delta>0 the ratio Prob(B>=u+delta)/Prob(B>=u) tends to zero by the same total-tail asymptotic, proving the vanishing overshoot. The second-moment tail argument also gives convergence of the conditional variance of the split.

## Near a cheap corner: two separate logarithms

Let delta_L,delta_R both tend to zero, at arbitrarily different rates. Then

    Prob(L<=b0+delta_L, R<=delta_R)
       ~ A / [2 log(1/delta_L) log(1/delta_R)],

where A≈1.80205 is Gauss's constant for the total lower tail. The reflected corner has the same law. Pick Y_i by log(Y_i)/Y_i=delta_i on its decreasing branch. Prime 3 must belong to L. The remaining occupied marks of each sign must avoid primes below their sign's threshold. A prime below both thresholds is forbidden both signs, contributing 1-2/(l-1); between thresholds it is forbidden only one, contributing 1-1/(l-1).

Conditioning on these prohibitions preserves independence over primes. At an allowed sign the occupation probability rises by at most a fixed factor, since the chance of an excluded sign is at most 1/4 for l>=5. Thus the expected post-threshold mass on side i is O(1/Y_i). Markov shows that deleting the remaining excess beyond delta_i loses only o(1) of the product uniformly. Divide the exclusion product by the two Mertens products for l≥5 through Y_L and Y_R. The two-sign factors give the Euler product from A; the intervening one-sign corrections start beyond min(Y_L,Y_R) and multiply to 1+o(1), since each is 1+O(l^-2). Together with the factor 1/2 for the orientation of prime 3 this proves the stated constant.

The support of the joint law is exactly the union of the two closed quadrants (L>=b0,R>=0) and (L>=0,R>=b0). Necessity is the mark at 3. For sufficiency, choose its orientation and approximate arbitrary residual masses by two disjoint finite sets of sufficiently small prime weights, which is possible since all weights tend to zero and their total sum diverges. Prescribe those sets, prohibit the remaining marks through a large finite cutoff, and use the small expected unprescribed tail; every such neighborhood then has positive probability.

These are statements in the limiting prime law. The truncated variance 0.6214698 through one million is a numerical replay, not an estimate uniform in a moving threshold on finite prime samples.
