# The explicit localization frontier of the curved-strip Pollock bank

This is an optimization *within* [Hadamard's curved-strip bank](hadamard_pollock_localized_center_defect_bank_20261211.md), not an optimality claim across other constructions. If the prescribed defect width is Y^(2/3−ν), the strongest allowed center exponent κ (as a supremum, since the estimates require slack) is
```
   κ_*(ν) = 2/21 + 5ν/7,   0≤ν≤4/33;
          = 2/15 + 2ν/5,   4/33≤ν<2/9.
```
For every fixed η>0 sufficiently small, each prescribed interior window of center width O(Y^(1−κ_*(ν)+η)) and defect width O(Y^(2/3−ν)) has at least Y^(4/3−2ν−o(1)) distinct actual targets. All witnesses retain the positivity, primitive offsets and distinctness in the source theorem. At ν=1/16 this gives center width O(Y^(289/336+η)) instead of O(Y^(7/8)) for the same exponent 29/24 in the target count.

Indeed, the two analytic and collision ceilings bound δ by
```
        δ_*(ν) = min((1/3−ν)/7, (1/3−3ν/2)/5).
```
They cross at ν=4/33. For any δ>0 below this bound, 4δ+ν<1/3, so κ=2δ+ν is the active localization constraint; it is strictly below the inverse-slice ceiling κ<1/3−2δ. Taking δ=δ_*(ν)−η/2 gives κ=κ_*(ν)−η. In the incidence exponent 4/3+2δ−κ−ν the two occurrences of δ cancel exactly. Conversely the two δ ceilings and κ≤2δ+ν forbid higher κ in these inequalities. For fixed ν every target-window consequently has some integer center supporting at least Y^(1/3+κ_*(ν)−2ν−η−o(1)) targets, by averaging over the O(Y^(1−κ_*(ν)+η)) possible centers. This is a statement about a center inside each window, not about a prescribed integer center.
