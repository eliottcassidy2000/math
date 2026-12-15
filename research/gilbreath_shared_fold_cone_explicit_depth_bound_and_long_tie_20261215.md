# A longer accidental tie survives every adjacent check on a real prime panel

In the consecutive-prime window
`188491, 188519, 188527, 188533, 188563, 188579`,
the half-gap rows are
```
14, 4, 3, 15, 8
10, 1, 12, 7
 9,11,  5
 2, 6
 4
```
Every row-0 entry is positive and distinct. Every adjacent distance through the entire fold, even comparing it with all other adjacent distances at other levels, is positive and distinct: their common pool is {1,2,4,5,6,7,9,10,11,12}. But the two row-0 edges (0,2) and (1,3) are in the same gap-2 channel and both read 11. Their residual is the nonzero linear form g₀+g₁−g₂−g₃ = (2p₂−p₀−p₄)/2. So the tie is accidental, caused by a three-term progression on every other prime in that part of the window. A short perturbation of the first prime position changes its sign without changing any adjacent ranks or turn signs. Of course the full numerical signed adjacent differences determine that residual by summation; it is *separation and order checks alone* that miss it. This is a real counterexample to certifying the full same-channel sweep by adjacent checks, not a bad exit at the prime-2 wall.

## Count the shared dependency cone once

For a root gᵢ^(h) of the fold (row zero consists of positive half-gaps), its gates in row ℓ≥1 are the interval [i,i+h−ℓ] if ℓ≤h. For a stencil of s named roots (i_j,h_j), let
`B = sum_(ell>=1) | union_j [i_j,i_j+h_j−ell] |`;
omit empty intervals. Let m=min h_j. Then the union of the prime-coordinate intervals [i_j,i_j+h_j+1] gives the available prime support K. For a comparison of two absolute distances, its two pre-absolute collision forms, considered up to reversal of the whole sign, have a **menu** of size at most
`2^(B−m+1)`.
Indeed record a sign bit per distinct fold gate; this determines all signed root forms. Simultaneously flip every sign on row ℓ for any 1≤ℓ≤m. Each named root form flips its overall sign, hence the compared word is unchanged up to overall sign. These m actions are independent on the formal gate assignments. An extra binary choice selects which distance enters with minus sign before the test. Excluding impossible sign tapes and zero words can only lower this bound. For lower-arity or a single signed test, drop the unused sign factor. No bound on coefficients in the slab argument is needed: one nonzero integer coefficient restricts its variable to O(T+1) choices.

For equal depth h, let g_j be the consecutive differences between the sorted distinct root indices. With T_h=h(h+1)/2, the exact gate and support charges become
```
B = s T_h − Σ_j T_(max(0,h−g_j)),
K = h+2 + Σ_j min(h+2,g_j).
```
At horizontal level with cone length q, each next interval contributes exactly min(q,g_j) sites; summing over q=1,…,h proves the first equation. The same argument with q=h+2 proves the second. This partitions the stencil by the *actual overlaps*, not a Cartesian family of independently chosen signs for its roots.

## Explicit depth tradeoff for local reads

For roots confined to one radius-R horizontal patch with depths≤D, where R is the span of starts and fixed, B≤T_D+R D and K≤D+R+2. There are polynomially many relative templates in D after deleting unmarked gaps outside the stencil (for fixed R and at most four roots). To see the same point for a union of b bounded patches, compress the uncovered gaps and record only whether adjacent prime sites are identified; with ≤4 roots there are polynomially many relative templates at fixed patch width, since only displacements ≤D+R+1 can change overlap. For local pairs of adjacent distances the two patches can each have span 1; then B≤2T_D+2D and K≤2(D+3). In each case keeping the artificial prime anchor adds at most one active site.

In the [uniform Bonferroni sieve](https://github.com/eliottcassidy2000/math/commit/ea5d3b9c7d86b37cb1d3c2b12fa1cb766d5f3408), let ℓ=log log X, depth D~a√ℓ, window length H~exp(b₀√ℓ), and mesh T=(log X)^β. The one-patch exponent is at most
`−(1−β)ℓ + ((log 2)/2) D² + D log H + o(ℓ)`,
since there are at most K+1 endpoints including the optional anchor, and the support sum leaves exponent k−2≤K−1. Two patches replace the two positive coefficients by log 2 and 2. Thus the same actual-prime estimate applies to all reads in these local menus whenever
`((log 2)/2)a²+a b₀ < 1−β` for one patch,
or `(log 2)a²+2a b₀ < 1−β` for two adjacent-link patches.
This makes explicit the depth and horizontal overlap gains over the four-cone count, and does not claim that the local menus certify the full sweep. The [fixed-depth local support tradeoff](https://github.com/eliottcassidy2000/math/commit/61c36cda4e46af1f8ddcf57ca5edf147ca897) and the [whole-bank comparison word sieve](https://github.com/eliottcassidy2000/math/commit/7c995ff9f6cc7aa868bdbeb9bce04f9633430a34) are complementary. Stronger signs or terminal-wall control do not follow.

The [companion script](../04-computation/gilbreath_shared_fold_cone_explicit_depth_bound_and_long_tie_20261215.js) verifies consecutiveness by trial division across the entire marked interval, checks the failed and passing comparisons, and checks the two exact interval-union formulas on 9,072 deterministic stencils. The [exact one-root magnitude alphabet](https://github.com/eliottcassidy2000/math/commit/c7b9b34f7f2ef99310b764c6e97a5c1a65d1457d) supplies a complementary deduplication for one root; the present gain is from sharing gates across nearby named roots.