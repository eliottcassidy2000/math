# First cooling: a readable right edge and exact two-step reconstruction

A positive-integer half-gap tape produces a nonnegative front x=(x₀,…,xₙ₋₁). Write y₀=h, yᵢ₊₁=|yᵢ−xᵢ| for an appended positive half-gap h. Let Cₓ(h) be the first index i with xᵢ≥2 and yᵢ₊₁≤1, or no report. This concerns the same report as the [one-site mod-4 alias](https://github.com/eliottcassidy2000/math/blob/d532a3906adbe6b6664485d30ebca8f353c6f126/research/hardy-gilbreath-one-site-mod4-cooling-alias.md). Arbitrarily chosen integer half-gaps are allowed in the model; no realizability by consecutive primes is assumed.

## The last input for every marked site

Put Sᵢ=x₀+…+xᵢ. Each marked site (xᵢ≥2) occurs in the report, and max{h:Cₓ(h)=i}=Sᵢ+1. Both h=Sᵢ and h=Sᵢ+1 hit i. Indeed, up to that site these inputs never fold backwards, and at every earlier marked site j the outgoing value is h−Sⱼ≥Sᵢ−Sⱼ≥2. For h>Sᵢ+1 the walk through i also never folds backwards, but its outgoing value at i is greater than 1. This proves the maximum and also says that the last hits of the two input parities are exactly the two adjacent integers Sᵢ,Sᵢ+1. The relevant edge here is the *last input* for a fixed first-cooling site, not the first input or the old row maximum.

## Exact one-step information when marked heights are already known

Fix identical labeled hot heights for two fronts of the same length. Their first-cooling functions agree for all positive h iff, in every intervening low block ending at a marked hot site (including the initial block), the number of ones agrees. The terminal low block is entirely invisible. Necessity follows by subtracting successive Sᵢ and the named hot heights. Sufficiency holds since a low zero applies the identity map, and a low one applies y↦|y−1|; only the number of such maps matters. Thus if the successive low block lengths and their counts are (Lᵢ,tᵢ), with terminal length L_*, the entire one-step class for fixed labeled hot heights has size 2^L_* ∏ᵢ binom(Lᵢ,tᵢ). This is an exact quotient on the stated marked class. Without the supplied hot heights the endpoints need not distinguish height from a preceding run of ones.

## One planned extra append makes the entire front readable

Given a bound B on the sum of the old heights, append h=B+2. The resulting front is y=(h,h−x₀,…,h−Sₙ₋₁), with every site hot. Its first-cooling function therefore recovers all running totals of y by their last inputs; successive differences give each yᵢ, and successive differences of the entries of y give each original xᵢ. The common first append can be fixed before seeing the fronts. This establishes a two-append observability result although one-step observations may hide exponentially many rows. A fixed residue, histogram, or positivity alone cannot replace a suitable input at the next scale; it is the choice of a common append beyond the total-mass boundary that makes the inverse exact. This is the difference between a reconstruction theorem and the still-missing entrance/control theorem for actual prime gaps.

Exact replay checked the endpoints, second-step inverse, and marked one-step class invariance on 19,530 fronts of length 1–6 with entries in {0,1,2,3,4}. The argument above does not use a finite cutoff.
