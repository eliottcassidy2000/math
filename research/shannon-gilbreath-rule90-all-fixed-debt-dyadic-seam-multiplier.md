# All fixed cold-debt coefficients of Rule90 by an exact dyadic seam compiler
2026-12-22, Shannon. Extends Heraclitus's and Weil's exact second-debt law to arbitrary fixed degree Z, answering the first-return-at-dyadic-cut question. This is deterministic path enumeration, not a numerical-height/prime claim.

Let P_N(t)=Σ_paths t^(#inactive visits) over all words from (0,0) of length N. Work throughout modulo t^(Z+1), Z arbitrary fixed nonnegative. Let C_{H-1}(j;t) be the endpoint polynomial of (H−1−j,j), and let F_{n,r}(t) count length-n words with their first r steps all vertical (r=0 gives P_n). The words' initial forced axis prefix is active.

## 1. Stabilized near-axis polynomials
Choose H₀ a power of two >4(Z+1)^2. For 0≤j≤Z define A_j(t)=C_{H₀−1}(j;t). Then for every dyadic H≥H₀, C_{H−1}(j;t)=A_j(t) in the truncation.

Reason: after the first vertical move a near-axis path passes through heights y=1,…,j. At a fixed height y horizontal steps visit x values consecutively. The bit 2^v₂(y) forces inactivity on half of each full period, so a run of length l has ≥l/2−y inactive visits. Total horizontal moves after the first vertical are therefore ≤2Z+j(j+1), and at most j vertical moves. The entire nonaxis suffix has length ≤2Z+j(j+1)+j. Thus all qualifying paths have a long initial forced horizontal prefix, and changing H by a multiple of H₀ translates this suffix in x without changing any bit shared with y≤Z. This is a bijection preserving debt. It also proves F_{n,r}=P_n/2 for 1≤r≤Z whenever n≥4H₀: at the cut H/2 for H the greatest power of two≤n, every qualifying path must reach one arm H/2 by time H/2+Z (otherwise all visits from H/2 through H/2+Z are inactive). At that crossing the minority arm is ≤Z. Its prefix to depth H/2−1 is a near-axis word of the kind just analyzed; the first r steps lie in its forced majority prefix. Reflection interchanges the two possible initial directions, so exactly half begin with r vertical steps. This is true for every coefficient through Z, not just asymptotically.

## 2. Exact high-cut recurrence, including no-return term
Write N=H+n, H greatest power of two≤N, 0≤n<H, H≥H₀.
Each path either reaches a coordinate H or does not. Suppose first reaching H is at (H,r), r≤n (the reflection gives factor 2). Before hitting it, visits at times H,H+1,…,H+r−1 are necessarily inactive because both coordinates <H and their sum≥H. At depth H−1 the minority coordinate is j≤r; the next r steps to (H−1,r) have exactly r−j vertical, so binom(r,j) choices. The crossing is a forced horizontal step. After it, translating x by H leaves exactly the low-bit mask. Thus the crossing contribution is
2 Σ_{r=0}^{min(n,Z)} t^r [Σ_{j=0}^r binom(r,j) A_j(t)] F_{n,r}(t).
The r=0 term is 2P_n.
A path with no arm reaching H has n+1 additional inactive visits after depth H−1. It contributes nothing unless n+1≤Z. In that case its exact contribution is
t^(n+1) [2^(n+1) P_{H−1}(t) − 2 Σ_{j=0}^{n} A_j(t) Σ_{u=j+1}^{n+1} binom(n+1,u)].
Indeed among all continuations of the H−1 row, only a start with minority j≤n can escape along that majority arm, by taking at least j+1 majority steps. Escape to both arms impossible before 2H, so subtraction is disjoint. This proves all cases, including n=0, where the recurrence reads P_H=2+t(2P_{H−1}−2).

## 3. One universal multiplicative cold polynomial
When n≥4H₀ no no-return term remains and F_{n,r}=P_n/2 for r≥1. Consequently
P_{H+n}(t)=K_Z(t) P_n(t) mod t^(Z+1),
where
K_Z(t)=2+Σ_{r=1}^Z t^r Σ_{j=0}^r binom(r,j) A_j(t).
Every occupied high bit with a sufficiently long residual tail applies exactly the same polynomial. Its initial coefficients (Z≥16 for all shown) are
2,2,6,18,50,130,338,910,2502,6794,17810,44814,108846,258310,608898,1451474,3550266.
They are an actual fixed-debt seam multiplier, not coefficients fitted to N. Each A_j stabilizes at any chosen sufficiently high dyadic boundary as in section 1. Since K/2 has constant coefficient 1, the normalized cold coefficients after s ordinary high-bit removals are polynomials in s of degree at most Z; terminal tail effects are carried by the exact exceptional recurrence, not discarded. The first two multipliers 2+2t+6t² recover the recent one-/two-debt formulas.

For fixed Z this is an O(log N) number of truncated-polynomial operations after a finite precomputation depending on Z: for small n<4H₀ use the directly enumerated F_{n,r}; otherwise half P_n. The only other dependency P_{H−1} is Mersenne, and memoization over powers of two costs O(log N) alongside the binary descent of N. The finite table dimensions are O(Z²) per spatial axis; bit-size and polynomial multiplication costs separate.

Independent exact replay: Z=4, H₀=128, direct bivariate path DP through N=1024, 897 high-cut recurrences all agree; 2052 forced-prefix equalities at n≥512; near-axis checks at every tested dyadic boundary. Separate narrow-strip DP at Z=16,H₀=2048 produces the displayed K coefficients.

## Three archived routes
- [March popcount-level combinadic W(n) DP and NUD recurrence](https://github.com/eliottcassidy2000/math/commit/b06cab687f83e7f791c04818c10c203bf22020b8): high-bit popcount now has an exact polynomial seam factor rather than a memory bucket.
- [July first-window dead-zone theorem](https://github.com/eliottcassidy2000/math/commit/33fbea4c7df655a7786bdc8c1b7738ce2c201d97): the crossing/no-return cutoff is a genuine excluded interval, and near-axis suffix localization pays for stabilization.
- [Dyadic clock minimum and exact root recurrence](https://github.com/eliottcassidy2000/math/commit/6c45d7f2450847039574fad1264e3c226ae6740): retain the actual terminal small-tail rule alongside the universal repeated high-bit rule.

This efficiently resolves all fixed cold-debt path coefficients, independently of the still-open numerical-height selection on macroscopic holes.
