# A cold-run sieve that permits unbounded hot faults

**Theorem.** Write L=log X, fix 0<θ<1 and 0≤α<1−θ, and put k=⌊L^θ⌋. At each of the k next full-gap comparisons, allow a menu of at most C L^α signed increments. The menu can depend on the preceding gaps. Also allow at most s unrestricted comparisons, at positions not specified in advance, where 0≤s=o(k). Then for every fixed 0<λ<1−θ−α, the number of starts on actual consecutive primes in [X,2X] is
```
O_{θ,α,C,λ}( X exp(−(λ−o(1)) k log L/(s+2)) ).
```
The o(1) is uniform in s and the menus. No upper bound is imposed on the gaps, the menu entries, or the unrestricted increments in the conclusion. This is an occurrence upper bound, not a maximum-run bound.

For example, fixed menus {−8,−2,2,8} include the capped mixed branch with half-heights 1 and 4. For θ=4/5 and one arbitrary hot exception in any position, the count is at most X exp(−(1/15−o(1))k log log X), in the sense that any fixed constant below 1/15 is allowed. Thus the assertion remains meaningful even if the hot position and its height are not encoded by Rule 90. Taking s=0 and α=0 recovers the fixed-power scale of [Weil's short Brun products](https://github.com/eliottcassidy2000/math/blob/5e6264d6c2e431a4697a263da5cc6b9a4a6d5fd6/research/weil_gilbreath_near_logarithmic_cold_run_uniform_tail_20261214.md). Its stronger near-logarithmic constant-length assertion for pure cold runs is separate.

## Keep actual gap cost and number of reset parameters separate

Write η=1−θ−α, n=k+2, and G=exp(λ k log L/(s+2)). First discard starts whose next k+1 gaps include one exceeding G. Of such long gaps beginning in [X,2X], at most X/G+1 exist since consecutive-prime gap intervals are disjoint, including at most one crossing the right endpoint. Each can contaminate at most k+1 starts. Starts with a selected gap beginning beyond 2X must be among the last k+1 primes at or below 2X. The total discarded is O(k(X/G+1)). This is the one use of consecutive-prime **indices**; using the cost of the first gap alone would not handle new free choices in the middle of the word.

For remaining starts every gap is ≤G. Encode their offsets by an initial gap, the subset of unrestricted comparisons, and at each unrestricted comparison the **new full gap** (not its signed change). Each has ≤G choices even if no a priori height for a defect was given. Elsewhere make one of the menu choices; the preceding gaps determine which menu to use. Overcounting the subset by 2^k, the number of distinct offset lists is at most
```
(2 max(C,1) L^α)^k G^(s+1).
```
Every surviving profile has n distinct integer offsets of magnitude O(kG), so the difference product D has log D=O(k² log(kG))=O(k³ log L), uniformly. There is no need to partition the admissible sign-word language or assume its conditional branching independent.

## Uniform CRT on short divisor products

For the fixed profile and each sieving prime p, let ν_p count the distinct offsets mod p. Put z=L³ and use primes z<p≤y with y=exp(L/(10r)), where r is the least even integer at least 40k log L. These primes are all smaller than X eventually. Mertens gives
```
Σ_{z<p≤y} 1/p = (1−θ) log L−O(log log L).
```
The lost-residue sum is at most log D/(z log z)=o(k), because a residue class with t offsets loses t−1 classes but gives binom(t,2) factors contributing to D. Hence the ideal product satisfies
```
V=∏(1−ν_p/p) ≤ exp(−(1−θ−o(1)) k log L).
```
The actual count for the profile is at most X V+X e_{r+1}+O((r+1)(ny)^r). To see this, even Bonferroni retains only intersections of at most r prime forbidden sets. For each such subset CRT counts the expected fraction of the interval with at most O(∏ν_p) endpoint error. The next elementary symmetric sum e_{r+1} of the fractions ν_p/p bounds the difference between the truncated main fraction and V (apply Bonferroni to independent auxiliary events, not to prime occurrences). Since μ=Σν_p/p≤2k log L, we obtain e_{r+1}≤(eμ/(r+1))^(r+1), much smaller than the displayed product upper scale. The counting error has logarithm at most L/10+o(L), since r log n=O(k(log L)²)=o(L).

After the profile count, the main exponent is at most
```
−(η − λ(s+1)/(s+2) − o(1)) k log L.
```
Because η>λ, this is smaller than −λ k log L/(s+2) for sufficiently large X, uniformly in s. All floor errors total X^(1/10+o(1)), since the number of profiles is exp(O(k log L))=X^o(1). Finally log k=o(k log L/(s+2)) whenever s=o(k). The large-gap contribution therefore gives the stated exponent.

## Even a positive fraction of unrestricted changes

Before absorbing the factor k, the same proof is uniform for **all** 0≤s≤k. It gives
```
O(X k exp(−λ k log L/(s+2))) + O(X exp(−c k log L))
```
for fixed θ, α, C and λ, with c>0 depending on their strict margin. The first term is allowed to be trivial. In particular for s≤δ k and any fixed δ<(1−θ−α)/(1+θ), choose λ strictly between δ(1+θ) and 1−θ−α. The fraction of prime starts then tends to zero by the prime number theorem, since the first term divided by the number of prime starts is O(L^(1+θ−λ/δ+o(1))).

Concrete choice: θ=4/5, any fixed finite per-step menu, and s≤k/10. With λ=19/100, at most O(X/(log X)^(11/10−o(1))) starts qualify, or a fraction O((log X)^(−1/10+o(1))). Thus the test can allow **one in ten comparisons** to be entirely arbitrary, rather than only a fixed number of isolated spikes. Increments on the ordinary steps are allowed to be chosen by any rule with bounded branching based on the earlier gaps. This estimate is for those actual prime runs, not for the synthetic words. [Parmenides’s independent sparse-exception bound](https://github.com/eliottcassidy2000/abstract-structures/blob/61e1a588bcd0a5745b75f013f0388375401a53f0/abstract-concepts/gilbreath-prime-cold-sieve-sparse-exceptional-gap-changes.md) has the same reset cost in the s=o(k) regime and also treats near-logarithmic lengths.

## What does and does not transfer

- [The first uniform cold-run sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/ac3f3d2cd064af17f8b759418440bfd66c2abbdf/abstract-concepts/gilbreath-uniform-cold-run-stretched-exponential-prime-tail.md) introduced the collided-pair accounting used here; Weil's truncation avoids a gigantic full CRT modulus. The new step is the reset-parameter count and the bounded multiplicity with which arbitrary long gaps can contaminate earlier starts.
- Prime occurrences are not the same as finite-wheel entropy, admissible mountain caps, or a marked Rule 90 tail. In particular pure residue constraints with no restriction on the sizes of the ordinary signed-increment menus do not fit this hypothesis. Nor does a sparse family of launches show the infinite anchored wall never fails.
- [June's sector cap split](https://github.com/eliottcassidy2000/math/blob/d9a671ed8e7de6cb9d63a92314d4c137bf01fb69/01-canon/theorems/THM-535-lrc-finite-check-subadditive-split.md) prompted charging the large exceptional intervals before counting structured starts.
- [July's nonperturbative overlap audit](https://github.com/eliottcassidy2000/math/blob/0ecf1fe2d8508ade1aaa546255f3f88502b59aa1/07-reflections/the-density-floor-is-a-cv-bound-pz-on-the-avoidance-profile-macmini-S41.md) prompted pricing a remainder explicitly rather than suppressing the overlap term at growing depth.
- [October's Camion lifting audit](https://github.com/eliottcassidy2000/math/blob/315bd0cf5351729026ee7a46a26bc22c72524e22/05-knowledge/results/session25_spectrum_wiring_20261021/session25-additive-review/REVIEW.md) illustrated the difference between local constraints and a global algebraic composition. Here each short CRT subset is exact, but replacing those subsets by a full large wheel would destroy the endpoint estimate. No tournament congruence or absolute descent is asserted.
