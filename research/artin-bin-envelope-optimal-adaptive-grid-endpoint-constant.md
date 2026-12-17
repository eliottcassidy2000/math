# The exact second-order price of the scalar Artin bin envelope

This refines the scalar adaptive-grid conclusion in [the Artin mesh-factor analysis](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md). The arithmetic already uses a common grid with a common normalization B. Nothing below changes that hypotheses list, yields a new prime bound, or constructs an absolute shtuka.

Let f>0 be C² and nonincreasing on [0,X], W=∫₀ˣ√f(x) dx. For a partition into R cells [a_i,a_i+h_i], let E be Σ f(a_i)h_i². Then
`min E = W²/R + [W²/(2R²)] log(f(0)/f(X)) + O(R⁻³).`
The equal-√f-mass partition attains the formula. Moreover an exact optimum has Σ(ℓ_i−W/R)²=O(R⁻³), where ℓ_i=∫cell√f. Thus changing locations can improve that equal-mass rule only at order R⁻³ or smaller. The Artin envelope is positive, smooth and decreasing, so it fits for each fixed X and fixed outer parameters; the constants are not claimed uniform as those parameters vary.

**Proof.** Put g=√f and w(x)=∫₀ˣg. On a cell of w-length ℓ based at w, Taylor expand the inverse map x(w):
`g(a)²h² = ℓ² + b(w)ℓ³ + O(ℓ⁴),   b(w)=−g'(x(w))/g(x(w))².`
The expansion is uniform. For equal ℓ=W/R its cubic sum gives (W/R)²∫₀ᵂb+O(R⁻³). Here ∫b=log(g(0)/g(X)). Equal mass thus gives the desired upper bound.

For any minimizing partition write λ=W/R and V=Σ(ℓ_i−λ)². Monotonicity gives each cell cost ≥ℓ_i², so the upper bound forces V=O(R⁻²) initially and hence max ℓ_i ≤ λ+√V=O(R⁻¹). Therefore Σℓ_i⁴=O(R⁻³). In the cubic sum replace ℓ_i³ by λ²ℓ_i: the error is bounded by O(R⁻²)Σ|ℓ_i−λ| = O(R⁻³ᐟ²)√V. Then replace Σ b(w_i)ℓ_i by its integral, introducing another O(R⁻³) after the λ² multiplier since b is Lipschitz. The total equals
`W²/R + λ²∫b + V + O(R⁻³ᐟ²√V + R⁻³).`
Completing the square proves the lower bound, and comparison with equal mass then gives V=O(R⁻³). This separates the cost from a loose uniform trapezoid remainder: the unavoidable first correction depends only on the ratio of the two endpoint densities.

For f(x)=exp(−2x) on [0,1] the prediction is E_min=(1−e⁻¹)²/R + (1−e⁻¹)²/R²+O(R⁻³). The equal-mass points are x_i=−log(1−i(1−e⁻¹)/R), giving an immediate independent numerical check.
