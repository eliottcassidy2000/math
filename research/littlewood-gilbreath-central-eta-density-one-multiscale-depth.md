# One central prime gives an unconditional density-one eta decoding depth

Combine the [one-mark central decoder](https://github.com/eliottcassidy2000/math/blob/35763f5a979353a265966409508c7f2cf2f7b942/research/gilbreath-eta-central-prime-binomial-window.md) and the [first-moment sliding-span census](https://github.com/eliottcassidy2000/math/blob/819cdf8d6e1ec53454135a5e4b206bcb15f26fd2/research/heraclitus_gilbreath_eta_decoder_density_one_depth.md), but control spans on successively wider central windows instead of controlling a maximum gap or the total cone span.

Let L=log₂ X and B≥1. For all but O(π(X)/B) prime starts in [X,2X], one central prime mark and the eta-square triangle recover **all positive-depth entries** of the cone through
```
t = floor(L − (5/2)log₂ L − 2log₂ B − C),
```
for an absolute C and whenever t≥1. For B tending to infinity slowly this is unconditional density one. It saves a full log₂ L against the earlier two-endpoint unconditional guarantee, without assuming any uniform prime-gap bound. It is not an all-start or a prime-2 wall result.

## Proof

Write x_0,…,x_t for the cone starting at a prime in [X,2X], m=floor(t/2), S=2x_m, h=ceil(sqrt(t)). For j≥0 let r_j=min(t+1,2^j h+2), and let R_j be the distance between the outermost inputs in the index window [m−r_j,m+r_j] intersected with [0,t]. Stop at the first saturated window. For fixed j the average R_j over all prime starts is O(r_j log X). Indeed each fixed gap appears in at most 2r_j windows as the start slides, their summed gap length lies within [X,3X] for sufficiently large X (there are at least t successors in (2X,3X) by the prime number theorem), and there are asymptotically X/log X starts. Applying Markov at each j and summing Σ(j+1)^−2 shows that except for O(π(X)/B) starts, *simultaneously*
```
R_j ≤ C₀ B (j+1)² r_j log X.
```

Charge gap i by E_i=(x_(i+1)−x_i)|x_i+x_(i+1)−S|. Over any central window the charges sum to at most 2R_j²: each pair sum is within 2R_j of S and the gaps telescope. The top Pascal estimate is W=Σ_i binom(t−1,i)E_i. Separate the gaps into the first window and the shells of newly included gaps at each larger window. On shell j≥1 a gap index differs from (t−1)/2 by at least 2^(j−1)h up to bounded rounding error. The binomial coefficients there are at most C₁ 2^t/√t times exp(−c·4^j) with an absolute c>0. For example the central coefficient is O(2^t/√t) by Stirling, and the ratio at distance d is bounded by exp(−c' d²/t) by multiplying neighboring ratios and using log(1−u)≤−u. The first window simply uses the central coefficient bound. Therefore
```
W ≪ (2^t/√t) · B² t (log X)²
    · [1 + Σ_(j≥1) (j+1)^4 4^j exp(−c·4^j)]
  ≪ 2^t B² √t (log X)².
```
Every lower cell in the cone has its own nonnegative sub-Pascal coefficient vector bounded coordinatewise by the top vector: the top stencil contains each lower stencil, shifted to its own starting position, with multiplicity at least 1 by Pascal convolution. The same W consequently bounds the error at *all* positive-depth cells for the common S. Since the original row is even, nearest-even rounding of 24 times each transformed cell divided by S is exact once W<S. The specified t gives W≤C₂2^(-C)X and S≥2X. No independence, second moment of prime gaps, or maximal-gap input is needed.
