# Unconditional density-one decoding depth for prime eta-square cones

The [two-binomial curvature decoder](https://github.com/eliottcassidy2000/math/blob/d3d9b340392cf9c7fdc7d5b268daee6952ccfed5/research/heraclitus_gilbreath_eta_binomial_curvature_and_even_decoder.md) implies a near-logarithmic depth for almost every prime start **without a maximal prime-gap conjecture**. In contrast, the [gap-weighted all-start estimate](https://github.com/eliottcassidy2000/math/blob/6fa96248ead3feef9f92cee372addacb9d86b482/research/littlewood-gilbreath-eta-gap-weighted-decoder.md) uses a Cramér-scale assumption to protect *every* start.

Let ℓ=log₂ X and let B=B(X)→∞ with log B=o(log X). Apart from O(π(X)/B) of the prime starts P in [X,2X], the two marked endpoints of the cone and the eta-square rows recover every original positive-depth entry simultaneously through

    t = floor(ℓ − (7/2)log₂ ℓ − 2log₂ B − C),

where C is a sufficiently large absolute constant. For example, B=log log X gives an exceptional proportion O(1/log log X) and subtracts only 2 log₂ log log X in the B term. “Density one” is with respect to prime starts; it does not give an all-start assertion or bounds at the fixed Gilbreath wall.

## First moment of a sliding span

List the primes as p_i and let i run from a to b over p_i∈[X,2X]. Let R_i=p_(i+t)−p_i. By the prime number theorem, there are ≫X/log X starts and at least t successor primes in (2X,3X), for sufficiently large X. Since each individual gap is used by at most t of the spans, and all the contributing gaps lie between X and 3X,

    Σ_(i=a)^b R_i ≤ t (p_(b+t)−p_a) ≤ 2Xt.

Consequently all but at most 2X/(B log X) starts have R_i ≤ B t log X. No independence or distribution of adjacent gaps is used. A small fraction of long cones can spend the entire exceptional budget.

## Use the full cone's scale once

For every subcell up to depth t, use the same enclosing endpoints p_i,p_(i+t) and S=p_i+p_(i+t)≥2X. The two largest binomial weights at depth j are bounded by a constant times 2^j/√j, an increasing envelope for j≥1. Thus across all depths 1≤j≤t the scaled error is at most

    O( 2^t/√t · (B t log X)^2 )
      = O( 2^t B² t^(3/2) (log X)^2 ).

For the stated t, this is O(2^(−C)X), uniformly in all retained cones, since t≤ℓ and log X=(log 2)ℓ. Choose C so the bound is less than 2X, then nearest-even rounding is exact in every cell without additional endpoint marks or a per-cell union bound. The common endpoints enclose every subcell, which is what allows this stronger simultaneous conclusion.

The depth is a sufficient decoding guarantee, not claimed optimal. It says nothing about a cone whose endpoint span fails the budget, or about positivity of the recovered wall. Neither Hardy–Littlewood nor Cramér's conjecture is used.
