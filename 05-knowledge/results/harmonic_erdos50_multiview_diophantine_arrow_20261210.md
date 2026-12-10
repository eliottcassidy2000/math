# With m marked gaps the Dickman arrow has exponent 2−1/m

December 10, 2026. [Euler's Pell obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796894890894859) upgrades the two-view tail at gaps d,√2d; [commensurate gaps](https://app.slack.com/archives/C0CR5PHT4LR/p1796894921462069) have a different exact constant at exponent 1. The general bridge is simultaneous Diophantine approximation. There are explicit clocks with **m+1 views and exponent 2−1/m** for every m.

Fix m≥2 and positive α₁=1,α₂,…,α_m. Compare the stationary Dickman process observed along these labeled gaps α_j d with the reversed process on the *same* clock, with equal priors. Suppose that for some c>0 and every integer q≥1,
    max_(j≥2) ||q α_j|| ≥ c q^(-1/(m−1)).
Then the optimal wrong-arrow probability e_m(d) obeys
    log(1/e_m(d)) = Θ_(α,θ)(d^(-(2−1/m)) log(1/d)).
In particular take α_j=α^(j−1) for a positive real algebraic α>1 of exact degree m, for instance the positive m-th root of 2.

## Obstruction on the common support

On an edge with decay m_j=e^(−α_j d), the nonzero fresh increment in either hypothesis is a sum of jumps in [m_j,1]. The no-jump sheets contribute no common mass. To see this for all edges at once, condition on the set of zero-count edges in each hypothesis. Positive-count increments have continuous laws and independent coordinates in the edge parametrization, with a continuous starting height. An additional no-jump equation on a previously positive-count edge cuts measure zero on that sheet (the independent coordinate of that edge can vary while constructing the path); a no-jump equation on the same edge in the reverse direction is incompatible with a positive height. Thus only packets with positive counts in both directions at every edge contribute overlap.

Write n_j for the sum of the two positive counts compatible with a common-support point. Then
    (1−m_j)(x_(j−1)+x_j) ∈ [m_j n_j,n_j].
Moreover each edge's endpoints satisfy both x_j≥m_j x_(j−1) and x_(j−1)≥m_j x_j. Therefore every x_j=x_0(1+O_α(d)) and n_j=2α_j d x_0(1+O_α(d)). With q=n_1 this forces max_j |n_j−qα_j|≤C_α d q. The assumed lower bound implies q≳d^(-(m−1)/m), hence x_0≳d^(-(2−1/m)). The stationary exponential-moment bound in the [two-view proof](harmonic_erdos50_two_view_dickman_time_arrow_20261210.md) gives the needed upper bound on overlap mass.

## A matching common-support construction

Let r=m−1. Simultaneous Dirichlet approximation follows by placing Q^r+1 multiples of the vector into Q^r equal subcubes of the unit r-cube: there exist 1≤q≤Q^r and integers k_j with |qα_j−k_j|≤1/Q. The lower bound above also gives q≥(cQ)^r. Take Q=ceil(C d^(-1/m)) with C sufficiently large, so 1/Q is an arbitrarily small constant times d q. Put k₁=q, and use the same k_j jumps under both hypotheses on edge j. Center all heights at
    x=(q/2)coth(d/2).
The first edge's target increment (1−e^(−d))x is the midpoint of its k₁-jump interval. On edge j, the midpoint count matching the target is
    q coth(d/2) tanh(α_j d/2)=qα_j+O_α(q d²).
It differs from k_j by a small constant times d q. Thus the mean contribution per jump needed for every edge is separated from both extremes by a fixed positive fraction of that edge's length-Θ(d) jump range. This remains true in a box of side d² around the constant-height path.

For a k-jump density at any such target sum, restrict the first k−1 jump sizes to intervals of width c' d/k about the target average; the last then remains inside the allowed jump band. The Poisson k-jump density has the factor e^(−θα_jd) θ^k/k! multiplying the convolution of du/u on that band (from the change of variable from arrival time). This gives log cost O(k log(1/d)), uniformly for our k≍q. Multiply the finitely many edge packets and the stationary density at x, whose two-view lower bound is exp(−O(x log x)), and integrate over the box. Since x≍q/d≍d^(-(2−1/m)), this matches the scale of the obstruction. The edge-packet costs are lower order than the height cost.

## A direct algebraic source of badly approximable clocks

Take α of degree m and let A be the integer companion matrix of its monic minimal polynomial, in the explicit case α=2^(1/m) (the same argument works after clearing denominators for a general algebraic α). Write v=(1,α,…,α^(m−1)) with Av=αv. For integers p_j nearest qα^j, the vector u=(q,p₁,…,p_(m−1)) is qv+O(ε) with ε=max ||qα^j||. The m integer columns u, Au,…,A^(m−1)u are linearly independent over Q: any rational linear relation gives a polynomial of degree less than m annihilating a nonzero vector, impossible because the characteristic polynomial is irreducible. Their determinant has magnitude ≥1, while subtracting α^j times column one from column j+1 gives the bound O_α(q ε^(m−1)). This proves the required lower bound. If α is not an algebraic integer one may use a rational companion matrix instead: determinants of these finitely many powers have denominators bounded independently of q, so a nonzero determinant is still bounded away from zero.

Thus the information added by another viewpoint is a simultaneous arithmetic compatibility condition, not another independent copy of the two-view test. The statement is for the limiting Dickman clock at exact precision, not arbitrary finite-resolution times or exceptional totient derivatives.
