# Exact worst-history broadcast rate when marginal tilts fail to glue

This closes the exponential-rate question in [Euler's negative-correlation counterexample](https://github.com/eliottcassidy2000/math/blob/cc683c78fe67c864f3579df91689c3ee050db9aa/research/euler-negative-broadcast-physical-tilts-do-not-glue.md), for any fixed homogeneous positive binary channel with negative correlation and any fixed branching d. It concerns the largest conditional TV of one unread depth-n leaf between the two root hypotheses, optimized over all possible named histories, with an unlimited prior read budget.

Write the backward log-likelihood update f(x)=log[(q+(1−q)e^x)/(1−p+p e^x)], let rho=max |f'|, and let x_* be the unique point where the maximum occurs. Let [a,b] be the limiting physical interval of side fields: run the two extremal full-subtree likelihoods from −infinity and +infinity by applying d f to the opposite endpoints, then apply f to the limiting interval, order the outcomes, and multiply by d−1. Partial histories are bounded by the same full-subtree extrema, since their likelihood ratio is a positively weighted average over completions. The height intervals are nested; the endpoints converge whether or not the fixed points are attracting at a geometric rate.

Put h(x)=x−f(x). It is strictly increasing and onto. Define x_0 by clipping x_* to [h^{-1}(a),h^{-1}(b)]. Then the exact worst-history exponential base is

    |f'(x_0)|.

In particular if the free tilt is incompatible, the optimizer in exponential rate is a *constant* clipped field, not a nontrivial alternating cycle or a longer itinerary.

## Upper bound: an averaged constraint with an exact supporting inequality

Let g(x)=log |f'(x)|. With u=x−x_* there are constants K,A>0 such that |f'(x)|=A/(K+cosh u). This follows by writing the derivative denominator divided by e^x as a positive constant plus two opposite exponential terms centered at their minimum. Because f'<0,

    g'(x)/h'(x) = −sinh(u)/(K+A+cosh(u)),

which is strictly decreasing. Thus for t=g'(x_0)/h'(x_0), the function g(x)−t h(x) takes its global maximum at x_0 (differentiate and use h'>0). This supporting inequality retains the exact location where the derivative product pays for the side-field constraint.

Along a spine, in the direction from leaf to root, x_{j+1}=f(x_j)+e_j. So h(x_j)=e_j+x_j−x_{j+1}. Its average differs from the average side field by a bounded endpoint term divided by the number of levels. If x_*<h^{-1}(a), then t<0 and the mean h is at least a up to the endpoint error; summing g≤g(x_0)+t(h−a) gives the claimed upper rate. If x_*>h^{-1}(b), use t>0 and the upper constraint. Inside the interval t=0. For finite heights use the interval [a−epsilon,b+epsilon] away from the finitely many levels near the leaves, then let epsilon tend to zero. This proves an exponential rate, without assuming convergence speed. The first and last finitely many factors do not affect it.

## Lower bound: realize the constant side field

The side groups at different spine vertices are disjoint. At height r, the possible fields of each side group interpolate between the extreme values with mesh tending to zero: take the boundary realizing one extremum and switch the differing leaf labels one at a time until reaching the other. One flip changes its incoming log-field by at most B rho^(r−1), because its first message has bounded oscillation B and every later update is rho-Lipschitz; all other side messages along the change path are fixed. The endpoints are finite after the first edge. The same interpolation works with alternating endpoint signs for a decreasing update. This is the [binary boundary mesh](https://github.com/eliottcassidy2000/math/blob/03ecfc0358021a6ef6c821fc8805256d955180a5/research/shannon-broadcast-attainable-interior-optimal-tilts.md) used here with the feasible *side* interval, not the marginal whole-vertex interval.

At each level choose a field approaching h(x_0) by this mesh. These choices coexist in one complete history off the target spine. Since f is a strict contraction, the resulting x_j tends to x_0 as j grows from the leaf, even if the allowed fields converge slowly. The Cesàro average of g(x_j) tends to g(x_0). The exact conditional TV is the product of the tilted binary row differences |f'(x_j)|, including the unread terminal field x=0, giving the matching exponential lower rate. All finite boundary assignments have positive probability. This does not control typical histories or the sample threshold.

## The ternary counterexample, evaluated

For p=49/50, q=3/5 and d=3, set R(z)=(30+20z)/(1+49z). In odds coordinates the upper extremal endpoint U is the limit of the larger endpoint under the swapped recurrence (L,U)→(R(U)^3,R(L)^3). It is about 369.600423. The lower side likelihood is E=R(U)^2≈0.167934. The free optimum requires side likelihood 1/20, below E. The constant optimal odds Z therefore solve Z=E R(Z), giving Z≈0.345620. The exact base is

    1450 Z / [(1+49Z)(30+20Z)] ≈ 0.756979,

versus the unattainable free base about 0.791084. The equations (rather than the decimals) specify the exact rate. The supporting inequality rules out improving this rate by mixing individually infeasible best tilts with compensating neighboring tilts.
