# Capped optimal clocks have exact one-sided budget prices

The [monotone obstacle solver](https://github.com/eliottcassidy2000/math/blob/9fb215f73b8525935c4a314745a308de5de7f6e4/research/tournament-common-bias-capped-convex-budget-monotone-obstacle.md) specifies which speeds can move as the budget changes. That makes it possible to price an additional unit of budget exactly, including corners where every bond sits at a bound. Use the same positive interval constraints, common bias, and budget Σ c_j s_j^p=B. Ignore any bond whose lower and upper bounds coincide.

For the optimal s let x be a positive right ground vector in the symmetric A-coordinates, and set Q=Σ x_j²/s_j. Define the normalized marginal at each bond by
```
η_j = λ x_j² / (p c_j s_j^(p+1) Q).
```
This is invariant under scaling x. All free bonds have the same η. The floor marginals are no larger and the cap marginals no smaller. For every non-extreme budget:
```
 right derivative of the optimal gap = max_j η_j over j with s_j<U_j,
 left derivative of the optimal gap  = min_j η_j over j with s_j>L_j.
```
Thus where any bond is free there is a common derivative, equal to its η. Only all-saturated budgets can have kinks; these are not numerical failures of a clipped solver.

## Why the marginal is exact even at a corner

The gap for fixed speeds is differentiable (its positive ground state is simple). Differentiating the generalized Rayleigh quotient gives ∂λ/∂s_j=λ x_j²/(s_j² Q). Divide by ∂B/∂s_j=p c_j s_j^(p−1) to get η_j. The clipping inequalities are the first-order ordering just stated.

At a slightly larger budget every optimal speed is nondecreasing, so only noncapped bonds can contribute at first order. Their budget increments have nonnegative proportions summing to one, and the gap difference quotient is the weighted mean of their marginals up to o(1). The Taylor error is o(1) after dividing by the budget increment because on the positive box the L¹ speed increment is O(the budget increment). Conversely spend the whole increase on a single maximizing eligible bond as a test allocation. This proves the right derivative. At a smaller budget use the monotone decreases on nonfloored bonds and the single eligible minimizing withdrawal to get the left derivative.

For general speed vectors, λ(s) is the smallest eigenvalue of the linear symmetric pencil A^(1/2) diag(s) A^(1/2); hence it is concave. Mixing two optimal speeds fits within the mean budget by convexity of the budget cost, so the optimized gap is concave in B as well (strict if p>1 and the budgets differ, since mixing then leaves budget slack). In particular the corner slopes jump in the correct order.

## A genuine corner with uniform bounds

Take m=4, r=ℓ=1, and three bonds each with L=1,U=5/4 and c=1,p=1. At S=13/4 the optimizer is exactly (1,5/4,1). Its symmetric ground vector is proportional to (1,t,1), with t=(√41−1)/4>5/4, because λ=2−t=(5/4)(2−2/t). The ratio t/(5/4)>1 certifies that the middle bond belongs at the cap while both ends belong at the floor. Write Q=2+t²/(5/4). Then
```
 right slope = λ/Q,
 left slope  = (λ/Q) (t/(5/4))² > right slope.
```
Just below the corner the extra budget values the middle bond; just above it only the ends can use more speed. The example respects the same legal moves and stationary law on both sides. This is a local price law, not a global completion of the named reserve.
