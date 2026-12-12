# Exact finite-distance modulus for one unresolved pair at fixed total mass

[Hadamard's endpoint dichotomy](https://github.com/eliottcassidy2000/math/commit/bc5fbe33c9702d9bc936f95f8199599066918571) distinguishes square-root and 1/λ exponents when exact cuts leave only one unresolved pair. The same problem has an exact finite-distance answer, with an explicit realizability test.

Fix j slots below the unresolved pair and ℓ slots above it, weights in [0,1], total T, and sampled power λ>2. All other sorted coordinates agree between the two profiles and the pair sum is fixed within a comparison. For a prescribed nonzero sup displacement r of the pair, put

    M₀=max(r, (T−ℓ+jr)/(j+2)).

Such two profiles exist if and only if

    M₀+r≤1    and    T≥(ℓ+2)M₀+ℓr.

When they exist, the exact minimum sampled moment discrepancy is

    (M₀+r)^λ + (M₀−r)^λ − 2 M₀^λ.

The pair attaining it is balanced in one profile and spread symmetrically by r in the other. The remaining coordinates can be chosen to realize the total within their permitted intervals. This is an optimal statement over all lists with the specified j,ℓ,T,r, not a claim that every fixed exterior list admits that optimum.

## Proof

Write the pairs (M−w,M+w) and (M−w−r,M+w+r), after choosing their order so w≥0. For fixed M, the function of the half-spread w has increasing derivative by convexity of x^λ on [0,1]. Therefore the moment difference is smallest at w=0. This balancing is also physically legal with any exterior data that works for the wider pair: every lower slot may be at most M−w−r and upper slot at least M+w+r, and those agree even more easily with the balanced pair.

For the balanced/wider comparison, the total attainable range at a given M is the entire interval

    [2M+ℓ(M+r), 2M+ℓ+j(M−r)].

Each lower slot lies in [0,M−r], and each upper slot in [M+r,1]; arbitrary sums in these intervals can be achieved by choosing equal lower slots and equal upper slots separately and allocating the desired total. Thus M≥M₀ follows from nonnegativity and the upper end of the total interval. Both remaining constraints, M+r≤1 and the lower-end condition on T, get no easier when M grows. So feasibility at any M is equivalent to the two conditions at M₀. Finally the centered power difference is nondecreasing in M: its derivative is the centered second difference of λx^(λ−1), a convex function for λ≥2. Hence M=M₀ minimizes it.

When T≤ℓ, small r gives M₀=r and the minimum is exactly (2^λ−2)r^λ. When T>ℓ in the nondegenerate range T<j+ℓ+2, small r gives M₀→(T−ℓ)/(j+2)>0, and the minimum divided by r² tends to λ(λ−1)[(T−ℓ)/(j+2)]^(λ−2). At T=0 or T equals the full slot count there is no nonzero displacement. For λ=3 the exact feasible-case answer is simply 6M₀r², not just a small-r estimate.
