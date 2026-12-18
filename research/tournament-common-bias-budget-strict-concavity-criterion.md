# Exactly when the optimal clock budget curve is strictly concave

For the [capped common-bias clock](https://github.com/eliottcassidy2000/math/blob/9fb215f73b8525935c4a314745a308de5de7f6e4/research/tournament-common-bias-capped-convex-budget-monotone-obstacle.md), write Λ(B) for the optimal gap at budget Σ c_j s_j^p=B with p≥1 and positive lower and upper speeds. Assume at least one genuine budget interval exists. Then:

* For p>1, Λ is strictly concave across its feasible budget interval.
* For p=1, equality in the concavity inequality at an interior mixture of two distinct budgets is possible **only if the two optimal speed vectors are proportional**. Proportional feasible optima also suffice for equality.
* Thus for p=1 the only nontrivial affine portions are on the unconstrained optimal speed ray, while that ray fits inside the box. If the ray is infeasible at all budgets, the complete curve is strictly concave. Kinks such as the [all-saturated corner](https://github.com/eliottcassidy2000/math/blob/2578afc64cea2ea8c931daec8e44c5f960fb76c4/research/tournament-common-bias-budget-shadow-price-and-corner-kink.md) do not create affine segments.

The unconstrained ray for weighted linear costs is h_j/sqrt(c_j) with h=A^(-1)sqrt(c). Its feasible range is a single (possibly empty) closed interval of radial scales.

## Equality in the clock pencil

The spectral gap λ(s) is the smallest eigenvalue of the linear symmetric pencil K(s)=A^(1/2)diag(s)A^(1/2). It is concave. If equality holds in the eigenvalue comparison at a strict mixture of s,t, a minimizing unit vector for the mixture must minimize the two individual Rayleigh quotients as well. Put z=A^(1/2)u for that common vector u. Then

    diag(s)z=λ(s)A^(-1)z,    diag(t)z=λ(t)A^(-1)z.

Each entry of z is nonzero: z is a ground vector of A diag(s), which is diagonally similar to the irreducible symmetric tridiagonal ground problem with negative off-diagonals. Dividing the two equations coordinatewise forces s/λ(s)=t/λ(t). Conversely proportional speeds give equality by homogeneity.

For p>1, mixing the optimizers at distinct budgets spends strictly less than the mixed budget by strict convexity of the power cost. At least one bond can still be increased (otherwise the allocation already spends the top budget). Increasing any nonfixed bond strictly increases the gap by the ground-vector marginal, giving strict gap concavity. For p=1, mixing preserves the budget. Equality for the optimized value can occur only if the pencil comparison was also equality, hence the proportionality criterion.

## Why a proportional segment must come from the unconstrained ray

Suppose two distinct optimal budgets have proportional allocations. At an intermediate radial scale all bonds must be strictly inside their bounds: between two distinct positive multiples, no coordinate can still be on a floor or cap. In particular if there is an immovable bond, such a segment is impossible. Homogeneity gives the same ground ray throughout. The free-bond optimality equations say x_j/s_j is proportional to sqrt(c_j); inserting this into diag(s)Ax=λx gives Ax proportional to sqrt(c). Hence the intermediate speeds are on the weighted unconstrained ray above, and so are the endpoints. Conversely every feasible point on that ray is the unconstrained optimum at its budget and yields a straight proportional gap. The conclusion therefore identifies all linearity, rather than only locating possible kinks.

This is a value-function theorem for local speed tuning, not a physical Steiner compatibility statement.
