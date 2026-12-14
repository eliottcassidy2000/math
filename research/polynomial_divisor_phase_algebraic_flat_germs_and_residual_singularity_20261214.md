# The divisor phase has algebraic flat germs but residual second-order singularities

Let P be the log-2-periodic leading factor in the [clipped divisor budget](https://github.com/eliottcassidy2000/math/blob/f3fe2cbfa168b07aad4b34551466573fff61fd92/research/polynomial_divisor_clipped_budget_log_two_phase_20261214.md), and let ν put the rare-jump mass at the cusp phases −log m modulo log 2, indexed by positive odd m. The dense cusps do not prevent exceptionally regular pointwise expansions:

* At every phase θ with e^θ algebraic and θ not a cusp, and at Lebesgue-almost every phase, P agrees to **all orders at that point** with one analytic function of the form A e^(−τh)+B e^((1−τ)h) in the local increment h.
* There is a dense Gδ set of noncusp phases at which the symmetric second difference divided by h² is unbounded below. These phases do not admit a finite second-order Taylor expansion.

The first statement is pointwise flatness of the remainder, not analyticity in any open interval. Both statements concern the marked first-moment prefactor, not actual divisor frequencies.

## Atomic weights decay faster than any power of the odd address

The random rare-jump sum J satisfies E exp(sJ)<∞ for every fixed s>0 under the tilted law. Each coordinate contributes 1+O_s(p⁻²) to the corresponding product: valuations ≥2 give a sum of geometrically decreasing terms weighted by (v+1)^(s+τ). The odd part of exp J is the odd address m, at most exp J. Consequently
```
ν({cusp addresses m ≥ T}) = O_s(T^(−s)) for every s>0.
```
Conversely the mass at odd m≥3 is at least c exp(−C m): fix one retained root prime, set its valuation to m−1, and set every other coordinate outside the rare modes. The latter independent event has a positive probability bounded below, and the specified tilted valuation has at least exponential mass.

If e^θ is algebraic and θ not a cusp, its distance from the cusp with address m is ≫_θ m^(−B) for some B: normalized cusp exponents have form 2^k/m in a fixed compact interval, and the elementary algebraic irrationality bound follows by applying the minimal polynomial to the rational, or by the exact denominator gap when e^θ is rational. The logarithm is bi-Lipschitz there. For almost every θ the analogous distance bound with exponent 2 follows from Borel–Cantelli since ∑ m⁻² converges, with the finitely many initial addresses absorbed in the constant. In either case the ν-mass within distance |h| of θ is O_{θ,N}(|h|^N) for every N by the tail bound.

## Transport the cusp mass through the exact two-state equation

The periodized clipping kernel is the periodic Green kernel of
```
L = (∂+τ)(∂−(1−τ)),
```
with a negative unit derivative jump at its marked cusp. Thus LP=−ν in distributions. Start the homogeneous solution F at a noncusp θ with F(0)=P(θ) and F′(0)=P′(θ), the latter existing by the one-sided jump formula. The difference P(θ+h)−F(h) is the negative integral against ν between the endpoints of the fundamental solution sinh-type propagator. Explicitly for h>0 the integrand is [exp((1−τ)(h−s))−exp(−τ(h−s))] at an atom at θ+s; for h<0 use the reversed integral with its sign. In both cases the remainder is nonpositive and its magnitude is O(|h|·ν([θ−|h|,θ+|h|])). This proves the all-order expansion at the phases from the previous section.

For the opposite behavior, intersect (over T) the open unions of balls of radius exp(−m²) around cusp phases of odd m≥T, and remove the countable set of cusps. Each union is dense because every tail of the odd addresses is dense. At such a noncusp θ, infinitely many atoms of mass at least c exp(−C m) lie at distance d<exp(−m²). For h=2d the atom gives a negative term of magnitude ≫d exp(−C m) to the remainder on its side, and the other side contributes no positive cancellation. The homogeneous symmetric second difference stays O(h²), so the quotient along that sequence tends to minus infinity. This is a pointwise split between arithmetic phase addresses and residual phase addresses despite the same globally Lipschitz function.
