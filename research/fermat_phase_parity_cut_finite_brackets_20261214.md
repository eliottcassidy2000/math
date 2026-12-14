# Fermat phase: a parity cut and finite brackets for more wrong replies

**Scope.** Keep the original ten slots at 274177 and the two marked XOR slots 133547 and 135026. Added slots are distinct physical slots, read once in a fixed bank. The local columns below use only the large prime. The mixed lower bounds allow both primes and credit the retained small-prime bank. This recovers phase, not primality.

The [nested cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/996352445b37e7f527b6f9fbaa2a0bebfa6b16fc/abstract-concepts/fermat-phase-quotient/nested-cut-staircase.md) use total pair distances. The [physical histogram](https://github.com/eliottcassidy2000/math/blob/058e43acfcf75ffaf77eb5e6932cc2a4b66d30ac/research/fermat_quotient_distinct_raw_cut_capacity_20261214.md) gives the maximum 994 cross-block pair cuts per slot and just 96 columns at that maximum. Neither estimate spends the constraint that two words of the same weight parity have even distance.

## Parity is one extra cut, not one bit per pair

Assign each final codeword a parity bit, the XOR of all its replies. Appending this **formal** coordinate rounds every odd distance up by one and leaves even distances unchanged. In particular, distances that were at least 2s+1 are now at least 2s+2. On k representatives of distinct quotients, including this coordinate costs at most F=floor(k²/4) pair separations. If the retained distances sum to D and m further coordinates are appended physically, then

    mF + D + F ≥ binomial(k,2)(2s+2).

Equivalently, at least binomial(k,2)−F pairs have equal parity and must already exceed the odd target by one. The extra parity coordinate is **not** a raw slot or an extra query.

Here are independently checked representative sets (not claimed optimal), with their exact retained totals:

    k=3:  [16,34,29]                                   D=4
    k=9:  [19,14,30,48,4,59,21,27,45]                  D=136
    k=13: [30,59,48,21,55,14,44,4,19,27,42,36,33]      D=340
    k=15: [48,42,14,30,4,45,33,55,3,19,59,27,21,36,9]  D=490

These certify **29** extra slots at s=9, **40** at s=12, and **69** at s=20 for the local quotient. Each contrasts with 28, 39 and 68 from the initial nested cut staircase.

## Combine the parity debit with actual cut capacities

Across all 64 local phases, with four phases in each quotient, append the same formal parity coordinate. Its cross-quotient score is at most 1024. Therefore the physical retained and added columns alone must pay at least **1920(2s+2)−1024**. This is 896 more than the earlier total-cut target. Sort the 274,165 available physical scores and charge the largest distinct scores first. For whole-phase recovery the same method instead requires **2016(2s+2)−1024** and no within-block debit is subtracted from a physical score.

For both primes use [Riemann's CRT witnesses](https://github.com/eliottcassidy2000/math/blob/fef96827f3facc4ea75b29e5cb03d854998348b2/research/fermat_phase_physical_cross_block_cut_ceiling.md). The four small-prime phases 440,145,406,255 repeat one per residue in every quotient block; retained small-prime columns contribute 5040, and a new small-prime column pays at most 960. An independent exact check of all small-phase tuple costs at or below 21 recovers [Weil's unique minimum](https://github.com/eliottcassidy2000/math/blob/24b4823a83bc53e3c868dc5de2ac58281e8ef3e0/research/fermat_mixed_witness_small_bank_unique_minimum_20261214.md) within this repeated-tuple family. The parity coordinate still pays at most 1024 even though its value now depends on answers from both primes.

| Wrong replies | Local quotient lower | Local full-phase lower | Mixed quotient lower from total cuts |
|---:|---:|---:|---:|
| 9 | 29 | 29 | 21 |
| 12 | 40 | 40 | 33 |
| 20 | 69 | 70 | 64 |
| 50 | 185 | 188 | 180 |
| 100 | 379 | 385 | 374 |
| 200 | 767 | 779 | 762 |
| 500 | 1935 | 1960 | 1929 |

The mixed column states only what this certificate proves, not the strongest known mixed bound at every s. The parity argument changes finite budgets, not the linear coefficient of a chosen weighted cut. For [Littlewood's weighted lag vectors](https://github.com/eliottcassidy2000/math/blob/ebf7dbdaa27a1f9e940650e2960170814560c986/research/fermat_phase_weighted_physical_gap_cut_lower_bounds_20261214.md), if the minimum pair weight is w_min, the 896 same-parity cross-block pairs pay at least 896 w_min extra. Retaining the same weights and distinct-slot histograms gives weighted local/mixed lower bounds (186,181), (380,375), (768,763), (1936,1931), (3886,3881) at s=50,100,200,500,1000 respectively. This is a finite surcharge, not a different slope. [Replay of the weighted surcharge](https://github.com/eliottcassidy2000/math/blob/a35bc5be629f146ecb6d13f5927f6218aeff7a21/research/fermat_phase_parity_weighted_lag_replay_20261214.cjs).

## Physical constructions

The replay also verifies a single nested bank of actual large-prime slots. An exponential distance-deficit potential suggested its prefixes; no search result is trusted for correctness. Verification instead checks every one of the 2016 named phase pairs and checks that every slot is distinct and disjoint from the twelve retained positions.

| Wrong replies | Added slots in a verified full-phase bank | Exact minimum pair distance |
|---:|---:|---:|
| 9 | 38 | 19 |
| 12 | 50 | 25 |
| 20 | 83 | 41 |

Thus the same witnesses give upper bounds for quotient recovery as well; no optimality claim is made about these prefixes. The exact six-addition result for two wrong replies is unchanged.

After trying exchanges on those nested prefixes, a scan of all raw replacements found one further deletion at each target. The tighter full-phase witnesses use **37, 49, and 82** added slots, respectively. Their exact minimum distances are again 19, 25, and 41. The three tightened banks need not be nested. Together with the lower bounds, the local quotient brackets are 29–37, 40–49, and 69–82; for the whole local phase the last lower end is 70. [Exact replay of the cuts and all six witnesses](https://github.com/eliottcassidy2000/math/blob/b382507481fe42dcf3821a1622db971ef7217573/research/fermat_phase_parity_cut_finite_brackets_replay_20261214.cjs).
