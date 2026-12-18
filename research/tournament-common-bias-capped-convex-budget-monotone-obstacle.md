# Every bond speed is monotone in the capped budget

Combine [Euler's clipped linear allocation](./tournament-common-bias-speed-floor-cap-optimal-obstacle.md) and the [convex power-budget allocator](./tournament-fixed-gap-convex-budget-optimal-poisson-allocation.md). At common right/left ratio, prescribe arbitrary positive bond floors L_j, caps U_j, costs c_j, and exponent p≥1. As the power budget increases, **every optimal speed is nondecreasing**, even with unequal bounds and costs. Each bond can leave its floor at most once and reach its cap at most once. For uniform costs and bounds, the floors are the two endpoint intervals and the caps form a central interval.

## A scalar parametrization by the optimized gap

Let A be the symmetric Dirichlet tridiagonal matrix with diagonal d=r+ℓ and off-diagonal −b=−√(rℓ). In the positive box the reciprocal gap is strictly convex, by taking its strictly positive maximizing Rayleigh vector at an interior interpolation point. The budget sublevel Σ c_j s_j^p≤B is convex, and the optimum uses the budget unless all speeds are capped, because increasing any speed strictly increases the gap. Thus the interior-budget optimum is unique.

The first-order conditions, after absorbing a global scale into the positive ground vector x, are precisely
```
 s_j(x)=clip[(x_j²/c_j)^(1/(p+1)), L_j,U_j],
 A x = λ g(x),                 g_j(x)=x_j/s_j(x).
```
The clip follows by comparing the marginal benefit x_j²/s_j² with the budget multiplier times p c_j s_j^(p−1). Conversely, any positive x solving this condition gives the unique optimum at the attained budget; the positive eigenvector gives the bottom eigenvalue and convexity certifies the marginal conditions. The completely floor-fixed and cap-fixed endpoints can be treated separately or realized at sufficiently small and large ground-vector scalings.

Each g_j is nondecreasing: its exponent is one on a saturated region and (p−1)/(p+1) between them. Also g(t x)≤t g(x) for t≥1 because s_j(x) is nondecreasing. Set T_λ(x)=λ A⁻¹g(x); the Green matrix is strictly positive. Suppose x,y solve the equations at λ_x<λ_y. If t=max_j x_j/y_j≥1, then
```
 x = T_(λ_x)(x) ≤ (λ_x/λ_y) t T_(λ_y)(y)
   = (λ_x/λ_y) t y < t y,
```
contradiction at a maximizing coordinate. Hence x<y componentwise and s(x)≤s(y). At an equal λ and t≥1, the same argument with the strictly positive kernel says any strict inequality in any coordinate of g(x)≤t g(y) would force x<t y in all coordinates. Therefore equality holds throughout, x=t y, and their speed profiles coincide. The optimizer can have a nonunique ground normalization at an all-saturated budget, but not a nonunique allocation.

The optimized gap is strictly increasing with the budget between endpoints: unless at all caps, an additional budget permits a genuine increase on one bond. It is continuous by compactness and interpolation in the feasible box. Therefore the componentwise comparison in λ is also a comparison in budget.

## A constructive monotone solver

Choose λ strictly between the all-floor and all-cap gaps. Scale their positive ground vectors sufficiently small and large so every bond clips to the lower or upper bound respectively. With the small vector, T_λ(x)=(λ/λ_floor)x>x; with the large vector, T_λ(y)=(λ/λ_cap)y<y. Further scaling can ensure x≤y. Monotone fixed-point iteration from both ends converges in the intervening compact order interval. Either limit has the same unique speed profile by the comparison above. The achieved budget is a strictly increasing function of λ, so an outer scalar search finds the requested budget. No enumeration of saturation patterns is needed. This compares exact optimizers, not clips of the original unconstrained parabola.

## Uniform bounds: floors outside, caps inside

Assume all c_j equal and the same floor L and cap U everywhere. Reflecting the optimizer preserves the problem, hence uniqueness gives symmetric speeds and a symmetric positive ground vector. More is true: its discrete second differences are all strictly negative. Let M be its largest height and s_* the speed there, necessarily the largest speed since the clip is monotone in the height. The ground equation at a maximizer gives λ/s_*≥d−2b. Equality would force both neighbors to have height M, and propagation across the maximizers contradicts the zero boundary. For every site j,
```
 x_(j−1)−2x_j+x_(j+1) = [(d−2b)−λ/s_j] x_j/b < 0.
```
So the heights increase strictly toward the center up to the central reflection pair. Reading the monotone clip yields the floor–free–cap geometry on each half. Combined with budget monotonicity, each uniform floor interval only shrinks, and the central cap interval only grows as more budget becomes available. None of this requires altering the underlying legal port moves or attaining the three-clock reserve.
