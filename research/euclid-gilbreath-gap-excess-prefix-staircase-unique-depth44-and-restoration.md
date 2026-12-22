# Gilbreath gap-excess staircase: 2, 3, 7; unique first hit through depth44

Finite observation-model theorem, extending [Fermat's exact two-unit threshold](https://github.com/eliottcassidy2000/math/blob/b0dd0cde21e054ec1a3817ef2ab583754ec23b77/research/fermat-gilbreath-wheel43-restored-two-unit-cap-threshold.md). Keep actual indexed mod4 labels and the genuine odd-prime prefix through 37, wheel37 thereafter, and charge total positive integer gap excess above C(x)=min(154,floor(log(x)^2)). The half-gap absolute-difference recurrence is exactly the same as the pinned source.

## 1. Unique first failure of total cost ≤2 through full depth44

The cost-one safety extends from full depth40 to **45** (22,157,152 retained transitions, largest source label809, no hot apex). The zero-cost restriction separately checks 14,588,982 transitions through depth45.

For total cost≤2, through full depth44 (22,348,707 transitions, largest source label773), there is exactly **one first-failure prefix**, not merely one observed hot compressed state: preserve all primes through43 and replace47 by59. Its cost is2, half-gap apex4, full leading value7 at depth14. No other first-failure prefix at this cost exists through depth44, irrespective of changed label count or eventual restoration.

The stronger uniqueness claim uses a capped multiplicity extension of the exact truncated-edge DP. Each state stores minimum accumulated cost c and multiplicity min(2,number of distinct prefixes achieving c). On equal-cost merges add and cap at2; on lower-cost arrival reset the multiplicity. Never merge across physical endpoint labels. After first failure the path is discarded. At the only hot transition the stored multiplicity is one. This is sufficient to count all first-failure prefixes at minimum cost2: any prefix of such a path with nonminimal cost would be replaceable by a cheaper prefix with the identical future state, giving a cost≤1 first failure, already excluded. Every candidate before the horizon is below 41², so wheel37 equals primality in the search. The cap floors are certified by the rational atanh bounds from Fermat's replay.

## 2. Exact higher-prefix cost staircase through full depth29

With the same marked-color model, extend the protected true prefix. Direct enumeration of full integer edge states, not compression, gives:

| Last protected prime | Least total excess for first failure through depth29 | Exact minimizing first failure prefixes |
|---|---:|---|
|37–43|2| one, replace47 by59 (depth14, leading7) |
|47 or53|3| one, replace59 by71 after genuine53 (depth16, leading5) |
|59 through83|7| two, replace89 by109 after genuine83 (depth23, leading5), or replace107 by131 after genuine103 (depth27, leading3) |
|89 through103|7| one, replace107 by131 (depth27, leading3) |
|107|>8| no failure at cost≤8 through depth29 |

The first row is stronger by the depth44 theorem. Verify the other rows by exact enumerations for prefix47/budget3 (119,200 retained nonhot paths), 53/3 (49,931), 59/7 (130,453), 83/7 (958), 89/7 (449), 103/7 (13), 107/8 (5). Every single witness otherwise agrees with the genuine prime prefix before the terminal replacement. Intermediate prefixes follow by inclusion. Candidates stay in the prime-equivalent range of the protected wheel, and each listed witness uses a prime, so the same sharp threshold holds if the wheel is raised to the indicated last protected prime. These are finite thresholds, not an infinite cap sufficiency proof.

## 3. Exact restoration is more discriminating than the first wall

Require strict original cap after the one named overshoot, keep future indexed colors, and restore the same-rank genuine prime and then its full genuine exterior. Exact residue-lane interval reachability gives:

| Wheel | Witness start | Earliest restored odd index | Genuine prime |
|---:|---|---:|---:|
|53|71 after53|81,841|1,045,963|
|59 or83|109 after83| impossible | forced 113 at odd index23, next mod4=1 lane empty under C(113)=22 |
|59|131 after103|103,383|1,347,527|
|83|131 after103|345,108|4,948,057|
|89|131 after103|401,186|5,818,601|
|97|131 after103|484,119|7,117,057|
|103|131 after103|646,698|9,710,461|

All successful continuations were reconstructed exactly and satisfy the capped local gap law with the single named overshoot, true colors, wheel conditions, and the genuine exterior through odd index 2^20 (prime16,290,089, global maximum gap154). For the dead witness from109, after113 the possible next values are 117,121,125,129,133; each has a prime factor≤11, so the entire marked reachable set is empty. This is an actual obstruction, not a cutoff artifact.

## 4. The surprising common restoration set

[Erdős's strict-cap single-color witness](https://github.com/eliottcassidy2000/math/blob/e12587ad69bfca93b872e8ec4d6b7ea589a9514f/research/erdos-gilbreath-one-indexed-color-defect-strict-local-cap-wheel59-restored-sharp-first-wall.md) reaches157 at odd index22 and restores under wheel59 at 103,383. Our zero-color cost-seven witness reaches131 at odd index26, yet restores at exactly the same rank. This is not a numerical coincidence: their complete same-rank reachable endpoint sets first intersect at odd index32, and become **identical for the first time at index8,112**. Thereafter every allowed future label-set is the same, by the deterministic exact interval propagation. This directly explains the shared restoration index. The equality concerns the endpoint reachability register, not equality of the full Gilbreath difference arrays.

[Standalone replay of the cap census, multiplicity extension, explicit prefix thresholds, restoration and set merge](https://github.com/eliottcassidy2000/math/blob/b65a2b5f3d4add75841b7c669d37925393b54762/research/code/euclid-gilbreath-gap-excess-staircase-depth45.js). Each component was executed independently; the restored endpoints and checksums are pinned by exact comparisons.

## Three fresh archive mechanisms

- [Equal-size retirement tree dominance](https://github.com/eliottcassidy2000/math/commit/5c45897fff5aeefa82126ff198c74b16c56012d5) warns that identical dimension or order does not imply identical transition data; our state equality requires actual endpoint and truncated edge.
- [Pascal-trie named minimal dependencies](https://github.com/eliottcassidy2000/math/commit/e69bb00caef62c79fe3fa71e6396120a2f8c5d4b) distinguishes inclusion-minimal supports from scalar sizes. Here minimum cost plus capped path multiplicity distinguishes a single prefix from merely a single state.
- [Subsequential Markov Pascal packet laws](https://github.com/eliottcassidy2000/math/commit/9cfe44c34ae960c66d751799705d8a9189f801a4) keeps the actual packet correlations rather than a fair-bit summary. Our omitted edge tail is reconstructed exactly, not modeled probabilistically.

Next: extend beyond depth45 or derive a truly uniform ceiling on the uncooled register; prove a consecutive-prime constraint that forbids these nonconsecutive witness paths. None of the finite countermodels here refutes Gilbreath's conjecture.
