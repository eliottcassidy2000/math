# The uncapped ray is the only affine segment of the optimal speed-budget curve

For the [boxed common-bias speed problem](https://github.com/eliottcassidy2000/math/blob/9fb215f73b8525935c4a314745a308de5de7f6e4/research/tournament-common-bias-capped-convex-budget-monotone-obstacle.md), let Λ(B) be the optimal gap at weighted power budget Σ c_j s_j^p=B. With p>1 it is strictly concave between distinct feasible budgets. With p=1 there is at most one affine phase: precisely the portion of the unconstrained Poisson ray that lies in the box. Outside it the value curve has no straight interval, even when several constraints are frozen.

## When can equality in the speed interpolation occur?

For a positive speed vector s, λ(s) is the smallest eigenvalue of the symmetric linear pencil A^(1/2) diag(s) A^(1/2), so it is concave. If equality holds at an interior point between speed vectors s,t, the minimizing eigenvector at the mixture must minimize both endpoint Rayleigh quotients. Under the similarity to diag(s)A and diag(t)A this is a single positive right ground vector v. The equations s_j(Av)_j=λ(s)v_j and t_j(Av)_j=λ(t)v_j force s and t to be proportional because all v_j and (Av)_j are positive. Conversely proportional speeds give equality by homogeneity.

Now mix the two optimal allocations at distinct budgets. At p>1, strict convexity of Σc_j s_j^p leaves budget slack, and some bond can still be increased. At p=1 there is no slack, but equality requires those two allocations to be proportional. Every coordinate of their strict mixture is then strictly inside its bounds, since both speeds are positive and proportional with different scale. Such an interior optimum must follow the unconstrained ray proportional to
```
u_j=(A⁻¹ sqrt(c))_j / sqrt(c_j).
```
This follows from the [weighted Poisson formula](./tournament-fixed-gap-convex-budget-optimal-poisson-allocation.md) or the interior first-order equations. Thus the full affine budget region is exactly
```
[ (Σ c_j u_j) max_j L_j/u_j,  (Σ c_j u_j) min_j U_j/u_j ],
```
when the lower endpoint does not exceed the upper. It can be empty or a singleton. Conversely all budgets in that interval follow the unconstrained ray and the value is linear. A fixed-speed coordinate can collapse the interval to a point.

## Finite smooth shoulders, exact boundary prices

In any open phase with fixed saturation pattern and at least one free bond, the rescaled equation A x=λg(x) is real analytic near its optimum, treating saturated coordinates as clamped and the free ones with their power formula. Its Jacobian A−λ diag(g'_j(x_j)) is positive definite: the ground-state matrix A−λ diag(1/s_j) is positive semidefinite with one positive null vector, and the Jacobian adds a nonnegative diagonal term that is strictly positive on every free coordinate. Gershgorin is not needed; the null vector is enough to certify strictness. The Jacobian has nonpositive off-diagonals and a strictly positive inverse. Therefore x'(λ)=(A−λ diag g')⁻¹g(x)>0. Free speeds strictly increase and their weighted budget derivative is positive, giving an analytic Λ(B) by scalar inversion.

As budget rises each bond can leave its floor and hit its cap at most once. There are at most 2(m−1) candidate transition budgets, with coincident transitions counted only once. Where at least one bond remains free the [one-sided shadow prices](./tournament-common-bias-budget-shadow-price-and-corner-kink.md) agree. Fully saturated transition budgets may kink, but cannot occupy an open interval of budgets. Thus a flat active-set description need not imply an affine value curve; the latter occurs only on the genuinely unconstrained Poisson ray.

## Archive comparisons

- The [off-center convex transport envelope](https://github.com/eliottcassidy2000/math/commit/90e3353416dc46ba4d738bba61b13b6a621c56c1) finds one marked optimizer for many test functions. Here one marked optimizer works over an interval only after proportional scaling, and the shared positive Rayleigh vector is the exact test. With any genuinely active box side that exact proportionality fails on an open interval.
- The [two-slot moment dichotomy](https://github.com/eliottcassidy2000/math/commit/867d5ece7a20dc68a15722d2c77bda5fdbc9bf1c) isolates geometric weights as a case where a second test is vacuous. The analogous check here is not moment positivity: the two eigenvector equations force coordinatewise proportional speeds, so a second budget on the same ray contributes no new shape information.
- The [rung-ledger saturation episode](https://github.com/eliottcassidy2000/math/commit/99c1728e9ef5f99c6077a1411cb61bc9ec1ab307) distinguishes a finite cutoff from the mechanism certifying it. Here there is an exact at-most-twice event ledger for each named bond, because the scalar gap parametrization orders *all* the speeds. Coincident cuts merge event times but do not introduce oscillation. This is a finite optimization law, not a transfer of the arithmetic cutoff itself.
