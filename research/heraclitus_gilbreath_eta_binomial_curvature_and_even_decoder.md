# Eta-square Gilbreath decoder: charge curvature only where it is spent

[Euclid's endpoint decoder](https://github.com/eliottcassidy2000/math/blob/23b8cbe635ed8cabdc7347ceb5e92bb0fe7efb52/research/gilbreath-eta-square-transform-integer-decoder.md) uses an affine fit to the square and propagates its maximum error. The monotonicity of the prime tape lets us charge two finite budgets instead: the decrease and increase of its quadratic residual. Together with even-lattice rounding this improves the required scale without needing any additional marked value.

Let a cell of depth t≥1 have its own endpoints P,P+R; these may instead be supplied as a larger common enclosing interval with left endpoint P. Let S=2P+R, Q(x)=(x²−1)/24, and let b₁,b₂ be the two largest indexed coefficients of the row binomial(t−1,i), with b₂=0 at t=1. Write A_t=(b₁+b₂)/4. For an increasing positive real tape in this interval,

    |24 D^t Q − S D^t p| ≤ A_t R².

For odd integer input, D^t p is always even. Thus an exact transformed cell decodes by rounding 24 D^t Q/S to the nearest **even** integer whenever S>A_t R². If the transformed cell is reported with absolute error at most η in Q units, the same guarantee holds whenever S>A_t R²+24η. For actual primes >3 the Q-values are integers, so this also gives a whole-number reporting tolerance. All statements are per cell; without additional local endpoints one can keep the original common scale. None establishes a Gilbreath wall.

## Why only the two highest coefficients enter

Put x_i=p_i−P, f(x)=x²−Rx. Since first differences of p and of Q are nonnegative before the first absolute value, the first-row error is exactly e_i=f(x_(i+1))−f(x_i). Applying ||a−b|−|c−d||≤|a−c|+|b−d| another t−1 times gives the weighted bound Σ_i binomial(t−1,i)|e_i|.

The nonnegative sequence of tape positions crosses the minimum of f at most once. The first-row errors therefore consist of negatives followed by positives, with the single interval straddling the midpoint carrying just its *net* sign. Total negative magnitude and total positive magnitude are separately at most R²/4. Unless either sign is absent, their largest weights occur at distinct indices, so the sum of those two weights is at most b₁+b₂. The one-sign case is bounded by b₁ alone. This proves the claim; the rounding radius is S in scaled units because admissible answers are spaced by 2.

The binomial **error envelope** is sharp over weakly increasing real tapes: place the drop from endpoint to midpoint and the rise back to the opposite endpoint at the two largest-weight indices in their natural order, with constant stretches elsewhere. Strictly increasing tapes approximate this construction. This does not claim sharpness for the *actual nonlinear* error at every depth: signs may cancel beyond the first row. At depth two, the actual error bound R²/2 is attained by a 3-term arithmetic progression of odd primes (47,53,59 is one example). For depth 12 the new scale threshold is S>231 R², compared to S>1024 R² for rounding to arbitrary integers with the old error bound. Central binomial coefficients make the new scale O(2^t R²/√t), against O(2^t R²) with the uniform fit and integer decoder.

## Exact arithmetic check

Direct integer differencing checked the inequality on 6,300 weakly increasing odd tapes at depths 2–15 with varied interior points. Reproduce with any integer tape: compute the original and squared-minus-one apices by repeated adjacent absolute differencing and verify 4*abs(apex_squared_minus_one − S*apex_original) ≤ (b₁+b₂)*R². The proof above covers all depths and does not require the replay to be a sample of actual prime runs.
