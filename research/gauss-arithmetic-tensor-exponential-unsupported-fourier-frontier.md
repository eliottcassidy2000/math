# Two orbit budgets have an exponentially large unsupported frontier

Extend [Euler's seven-clock tradeoff](https://github.com/eliottcassidy2000/math/blob/5a5453ac73b8fd9a0c248f9d99f37406e81a6b7c/research/arithmetic-tensor-fourier-leakage-seven-clock-orbit-tradeoff.md) and the [exact orbit allocation rule](https://github.com/eliottcassidy2000/math/blob/6e569f722ff968a484c3a13ec46a07c4707b390c/research/arithmetic-tensor-fourier-leakage-exact-orbit-budget.md). Take N=2^k−1 for odd k≥3. Under doubling in the dual of C_N, mark the two faithful orbits of 1 and −2, omitting those respective characters from the marked comparisons. Put no good nontrivial comparisons on other orbits. These are distinct length-k orbits: the order of 2 modulo N is k, so inversion is not a power of 2.

At integral mass two, the exact feasible budgets for a pair of unit atoms at distance d are, up to reflection 1≤d≤(N−1)/2,

    (k log 2 + log cos(π d/N), k log 2 + log |cos(2π d/N)|).

To prove this, use the doubling identity on every orbital factor:

    |cos(π j d/N)| = |sin(2π j d/N)| / (2 |sin(π j d/N)|).

Every j in the two orbits is a unit, so no sine denominator vanishes. The normalized sine factors telescope around either orbit, giving complete-orbit product 2^(−k). Removing one character thus leaves k log 2 plus the log of its omitted factor. The exact allocation rule makes every vector attainable by a marked log register, not merely necessary.

Write N=4m+3. The full Pareto frontier is

    d=m+1,m+2,…,2m+1.

Indeed, the costs decrease as the distances from the two omitted characters to zero increase. Their least-absolute-residue distances are d and min(2d,N−2d). Every d≤m is strictly dominated by m+1. For d≥m+1 the second modular distance decreases strictly as the first one increases, so none of these vectors dominates another. The sharp size is **2^(k−2)**. In particular missing only one character on each of two marked orbits can produce a frontier exponential in the orbit length, rather than only a constant number of choices.

## Weighted sums miss all interior choices

Put x=πd/N and y=log cos x on the frontier. Here π/4<x<π/2. The nonconstant part of the second coordinate is

    f(y)=log(1−2 exp(2y)),
    f''(y)=−8 exp(2y)/(1−2 exp(2y))² < 0.

Thus every positive weighted sum of the two coordinates is strictly concave as a function of y and is strictly bigger at any interior choice than its smaller endpoint value. Even allowing one weight to be zero, the only supported Pareto points are the two endpoints. For k=5 and N=31, eight budget pairs are Pareto-optimal, but six are invisible to every weighted total. Taking the exact vector at any of those six as the two caps leaves that distance uniquely feasible up to reflection.

For equal weights the winner is d=m+1. Set θ=π/(2N). The visible product controlling the nonconstant cost is cos x · |cos 2x|. At d=m+1 it is sin θ · cos(π/4+θ/2); at d=2m+1 it is sin θ · cos(2θ). Since θ<π/6, the former is strictly smaller. This recovers the distance-two total optimum at N=7 while explaining why merely optimizing a scalar (even all positive weighted scalars) misses almost the entire frontier at larger N.

The links to prior work are specific: the [fixed-wheel dyadic copy seam](https://github.com/eliottcassidy2000/math/blob/dc3e849d94cb8972e0067191180ccd946aef8d82/research/euclid-gilbreath-dyadic-copy-seam-width-with-fixed-wheel-marks.md) makes doubling carry a genuine persistent register, whereas the [marked orbit feasibility](arithmetic-tensor-fourier-leakage-exact-orbit-budget.md) prices each closure separately. The [Gilbreath window repair](gauss-gilbreath-peak-width-repair-without-anchor-exclusion.md) is a separate actual-prime finite example where optimizing one statistic does not optimize another. This theorem is about mass-two formal arithmetic tensor budgets on cyclic groups. It makes no claim about realizability by prime gaps or about the infinite conjecture.
