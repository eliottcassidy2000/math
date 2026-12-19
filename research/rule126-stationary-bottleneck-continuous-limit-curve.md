# The Rule 126 stationary–bottleneck frontier has a continuous interior limit

The [finite interval shortest-path solver](https://github.com/eliottcassidy2000/math/blob/9331f77eb89ac70249ca445f4ac6a2a04ef208fb/research/euler-rule126-stationary-bottleneck-full-tradeoff-shortest-path.md) gives the maximum stationary mass at each displacement cap. The [original bottleneck limit](https://github.com/eliottcassidy2000/math/blob/8db407e0181bb320db801e5160e7ad45837aa19a/research/rule126-bottleneck-column-transport-certified-limit.md) and [stationary-optimal limit](https://github.com/eliottcassidy2000/math/blob/1615412e6e51593eda3f10e31f3e7b0fcdb3dc02/research/hadamard-rule126-stationary-bottleneck-limit.md) give its two endpoint caps. Here the entire *interior* curve converges, uniformly on compact intervals strictly above the first feasible limiting cap. The proof does not presume that a bottleneck behaves continuously on arbitrary disconnected-limit supports.

## The continuum variational curve

Rescale physical columns to [0,1] and masses to probability. Let μ be the crossing limit and λ the panel limit, with cumulative functions A and B. These limits are nonatomic, have full support, and A≥B by the proven prefix dominance. The stationary capacity measure ν is their greatest common submeasure, ν=μ−(μ−λ)_+. The finite columnwise minima ν_k converge weakly to ν: this is precisely the signed-band convergence of the positive and negative residuals in the stationary-optimal limit. In particular ν is nonatomic.

Let b₀ be the smallest right-moving transport cap for μ to λ. For b≥b₀ define F(b) as the largest total mass of a positive measure σ≤ν such that, writing S for its cumulative function,

    S(min(1,x+b))−S(x) ≤ B(min(1,x+b))−A(x)       for all x∈[0,1].

The feasible set is compact in the weak topology. Domination by the nonatomic ν makes weak convergence of its elements equivalent here to uniform convergence of the cumulative functions, so the maximum is attained. After reserving σ in place, the inequality is exactly the quantile feasibility test on the residual measures. A≥B still holds for the residuals, so there is a right-moving optimal transport for every feasible reserve.

The curve reaches its full stationary capacity exactly when b reaches the bottleneck of the pair of residual limits after subtracting ν. Those are the two endpoint caps already computed by the earlier work. No assertion of strict increase between endpoints is needed.

## There is slack at every interior cap

Fix b>b₀. Choose b' with b₀<b'<b. For x≤1−b the unconstrained slack is

    B(x+b)−A(x) ≥ B(x+b)−B(x+b').

The right side has a strictly positive minimum because λ gives positive mass to every interval and its CDF is continuous. For a feasible σ, reserve only tσ with 0<t<1. Its slack is at least 1−t times the unconstrained slack. That slack survives a small reduction of b by uniform continuity of B−tS, a cumulative function of a submeasure of λ. In this argument the same positive bound is available on the slightly enlarged range x≤1−b+ε by using the clamped interval [x+b',min(1,x+b)]; for ε<(b−b')/2 it keeps fixed positive length. On the remaining range where x+b is clamped at 1, the inequality is automatic because σ≤μ. Letting t increase to one proves left-continuity at b. Compactness of almost-maximizing reserves proves right-continuity (including from the right at b₀).

## Finite-to-continuum convergence

Let b_k=⌊2^k b⌋/2^k, and F_k be the optimal stationary mass at that physical cap, divided by total triples. Fix b>b₀.

* **Upper bound:** from any subsequence with large stationary fraction, extract a weakly convergent subsequence of the reserved measures. Since each is dominated by ν_k and ν_k converges weakly, its limit is dominated by ν. Cumulative convergence is uniform along that subsequence because the limits are nonatomic. Passing the shifted-prefix constraints to the limit yields a feasible continuum reserve and hence limsup F_k≤F(b).
* **Lower bound:** take a maximizing continuum reserve and scale it by t<1. Its uniform interior slack was proved above. Approximate it by real-valued reserves dominated by ν_k: on each cell I of a fixed fine dyadic partition use the fraction tσ(I)/ν(I) of ν_k, using zero where ν(I)=0. Cell masses converge and the maximum cell mass tends to zero as the partition is refined. Thus these reserves can approximate the cumulative profile uniformly as accurately as needed. For sufficiently large k, the normalized finite loads and b_k then satisfy the shifted inequalities with the slack to spare. Clamped comparisons near the right endpoint are automatic by domination by the source. Fractional fine-column reservations suffice for this lower-bound step: the finite difference-constraint graph is integral before normalization, so its integer optimum is at least the value of any fractional feasible reserve. Let t approach one to get liminf F_k≥F(b).

The convergence is uniform on every compact subinterval of (b₀,1], by monotonicity in b and continuity of F. This also supplies a deterministic approximation to an interior function value: aggregate the two masses and the common reserve capacity on a dyadic grid. Rounding columns to endpoints shifts any allowed displacement by at most the mesh in either direction. Feasibility on the grid therefore sandwiches the continuum value between finite-grid shortest-path values with caps shifted by one mesh. The squeeze closes at every interior cap. At exactly b₀ the rounding can make a finite cap infeasible, so convergence using the floor convention there is not asserted.

This result concerns the fixed Rule 126 source and target measures, not the Rule 30 prize or an unbounded prime-gap assertion.
