# Large-hit robustness becomes a squared-factorial occupancy law

The [all-leftover block product](https://github.com/eliottcassidy2000/math/blob/a6f9a0523b658a5d12e551171c43ce43b4987ec1/research/erdos935-robustness-block-product-all-leftovers.md) gives exact finite robustness weights. It has a simple large-hit limit, with an exact boundary penalty. Fix the number of blocks m+1≥2 and the number of leftover probes t. Let r grow with s=1−β/r for a fixed 0<β<1, and keep ρ∈(0,1) fixed. This preserves the strict split regime. If there is an internal block, the outer leftovers disappear in probability, and the internal allocation has weights proportional to the inverse squared factorials of its block counts. With only two outer blocks, the share is instead binomial. The near-optimal limit ε→0 is taken at each r before letting r grow.

## Derive the limiting ratios

Use the finite factors I_u and O_u from the cited formula. Here B/A=β/r and G/A=1−β, by A=G+rB. The scaling of s is essential; a fixed s<1 would eventually leave the split regime.

For fixed u and r→∞,

    I_u/I_0 = [(1−ρ)A β²/r²]^u (u!)² exp(βu) (1+O(1/r)).

Indeed the power of A decreases by u relative to I₀, B^{2u} contributes (Aβ/r)^{2u}, and (1+βu/r)^(r−u−1)→exp(βu). For the outer ratio use the exact product
O_u/I_u=(1−ρ)^(−r+1)∏_(i≤u)(1+λ/(Bi))∏_(d=u+1)^(r−1)(1−ρBd/(A+Bu)).
Relative to u=0, the first product contributes r^u[ρ(1−β)/β]^u/u!. The omitted first u factors in the second product tend to one. The remaining product ratio tends to exp(uJ), where

    J=∫₀¹ [ρ β² x/(1−ρβx)] dx
      = −β−(1/ρ)log(1−ρβ).

This follows by expansion of the logarithm, uniformly away from the vanishing denominator since ρβ<1, then a Riemann sum. So an outer leftover supplies **one fewer factor of r** in the inverse margin than an internal one.

## Two regimes in the actual strict-split scaling

If m≥2 (at least one internal block), for fixed t all robust mass concentrates on assignments with no outer leftovers. Among those the limiting weights are proportional to ∏_(1≤i<m)(t_i!)^(−2), since the common factors in I_u/I₀ cancel at fixed total. More precisely the probability of exactly j outer leftovers is O(r^(−j)), and has a positive leading constant times r^(−j) whenever an assignment with that j exists. The bound follows term by term from the finite number of allocations and the ratios just derived.

If m=1, both blocks are outer. The common r and exponential factors cancel at fixed total, leaving weights 1/(t₀!t₁!). The left share is therefore Bin(t,1/2). Thus the squared factorial is a genuine signature of an internal block, and the results distinguish two ends from an interior even as the marked block length grows.

This is a limiting allocation formula for fully spaced optimal confirmation banks, not an unconditional prime-start statement.
