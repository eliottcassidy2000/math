# What the first curvature coefficient can recover about pinned speeds

For a fixed strictly marked pin set P of size d and free set F, the unlabeled pole read becomes a labeled linear probe if the same pin speeds can be held fixed across cost settings on F. This extends the [two-pin scalar reconstruction](https://github.com/eliottcassidy2000/math/blob/97537bd96e27c6d68e6def9e9ef19aa081018e40/research/tournament-clock-two-pin-baseline-and-cost-coded-identification.md), but does not claim that two scalar curves suffice for arbitrary pin locations. The exact criterion below isolates which read directions are needed.

Let G=A^(-1). On the same phase, with b=√c supported on free bonds, the coefficient of λ² of B_b(λ) is

    Q(b)=Σ_(j∈P) R_j (G_(jF)b)^2.

This is already linear in reciprocal speeds R_j. Thus using sources b^(i) gives an exact linear recovery iff their matrix of squared Green evaluations has full column rank, if *only this coefficient* is used. Intercepts provide a separate nonlinear equation and higher derivatives can provide other information; no necessity is claimed for the full phase read. For sources restricted to a neighborhood of a strict positive baseline, full rank is possible iff the symmetric rank-one matrices g_j g_jᵀ, with g_j=G_(Fj), are linearly independent. If dependent, every evaluation kills the same linear relation. If independent, the quadratic forms are independent polynomials on every open set, so evaluations on that set span the full dual; choose a basis of d evaluations. This produces an exact fixed-phase read plan.

## Why entire pinned bridges are compressed by this one coefficient

For a pinned bridge between consecutive free sites u,v, Green entries at every other free site satisfy the homogeneous recurrence in the bridge coordinate. Therefore each g_j along this bridge lies in the span of two endpoint vectors and can be written

    g_j = a_j L + b_j R,

where L and R are fixed, independent free-coordinate vectors and the coefficients at interior positions are positive with strictly monotone ratio a_j/b_j. This follows by the explicit two Dirichlet interpolation solutions, proportional to sinh((v−j)θ) and sinh((j−u)θ) (or linear distances if θ=0). Their boundary vectors are independent because the Green principal minor on u,v is positive definite. Thus this bridge contributes at most three independent squared Green directions, and exactly min(3, number of pinned sites) within that bridge: expand into L², LR, R², and use the Vandermonde matrix in the distinct coefficient ratios. For an exterior pinned block all g_j are proportional, by the one-sided homogeneous Dirichlet recurrence, leaving only one direction regardless of its length. Different bridges may share directions; the statement here is a per-block bound and within-block rank.

In particular if exactly two pins lie on the same interior bridge and all other speeds are known or absent, two generic positive cost settings suffice, even when the baseline pole read hides a mode. A long bridge cannot be decoded by arbitrarily many quadratic probes alone; the first curvature coefficient only retains three mixed moments of that physical block. This is a reason to use the [higher polarized resolvent](https://github.com/eliottcassidy2000/math/blob/536925d7df335461ce5f94520245f6384f014085/research/tournament-clock-multiport-polarization-recovers-pin-bridges.md) rather than keep adding sources at the same derivative order.
