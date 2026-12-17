# Sharp second-order cost of the adaptive Artin envelope grid

The [mesh-factor audit](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md) gives a leading scalar adaptive-grid cost, but no coefficient of its O(R⁻²) remainder. For a positive, decreasing C² envelope f on [0,X], let L=∫₀ˣ√f(x)dx. Among all R-cell interval partitions, the optimum left-sampled cost is

`min Σ (x_(i+1)−x_i)² f(x_i) = L²/R + [L²/(2R²)] log(f(0)/f(X)) + O(R⁻³).`

The grid of equal increments of ∫√f attains this two-term optimum. This is a scalar discretization result for the explicit Artin envelope, not a license to change the grid in the original arithmetic inequality.

## Proof

Use mass coordinate s=∫₀ˣ√f, and let z_i=s_(i+1)−s_i. Taylor expansion of the inverse map gives, uniformly,
`(x_(i+1)−x_i)² f(x_i) = z_i² + c(s_i) z_i³ + O(z_i⁴)`,
where `c(s)=−f'(x)/(2f(x)^(3/2))`. The function c is bounded and Lipschitz. In particular, with equal z_i=q=L/R, the cubic sum is `q²∫₀ᴸ c(s)ds+O(R⁻³)`. The integral is `(1/2)log(f(0)/f(X))`, by ds=√f dx. This proves the upper bound.

For the lower bound it suffices to examine grids whose cost is no more than this upper candidate. Monotonicity and Cauchy–Schwarz give cell cost ≥z_i². Therefore `D=Σ(z_i−q)²=O(R⁻²)`, so max z_i=O(1/R). Now
`|Σ c(s_i)(z_i³−q²z_i)| ≤ C R⁻² Σ|z_i−q| ≤ D/2 + O(R⁻³)`
by Cauchy–Schwarz followed by completing the square. Also the weighted sum `Σ c(s_i)z_i` differs from its integral by O(1/R) since c is Lipschitz, and `Σz_i⁴=O(R⁻³)`. Insert these three estimates into the cell expansion: total cost is at least
`L²/R + q²∫₀ᴸ c(s)ds + D/2 − O(R⁻³)`.
The positive D term is why accumulating extra mass in a few cells cannot beat the coefficient. For the decreasing Artin envelope the second term is a real, positive penalty, not an artifact of the equal-mass recipe. If X=0 the cost is zero.

The [original one-bin bound](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M35510.lean#L16-L36) and [correlation caller](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M14861.lean#L18-L41) still use the common bin width and its same-integer-part condition. No new prime estimate or absolute-shtuka construction follows.
