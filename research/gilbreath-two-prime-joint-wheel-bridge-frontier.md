# Full capacity frontier for the joint 29–31 Gilbreath bridge lift

Keep the ten named extreme depth-37 gap words: six five-hot and four two-hot. Keep the full wheel through 23, then test 29 and 31 together. Only the connecting gaps are subject to the cap; no hot quota is imposed between words. A mark is a type and an allowed start phase on the common wheel. The finite strip capacities are:

| Physical gap cap | Surviving directed phase pairs | Maximum marks |
|---:|---:|---:|
| ≤38 | 0 | 1 |
| 40 | 4 | 2 |
| 42 | 12 | 2 |
| 44 | 24 | 2 |
| 46 | 30 | 2 |
| 48 | 139 | 3 |
| 50 | 811 | 9 |
| 52 | 931 | 9 |
| 54 | 6,953 | 48 |
| 56 | 33,115 | 136 |
| 58 | 106,276 | unbounded |

Odd caps give the previous even row. The 326 marked phases separate by type as \(20,25,48,20,25,48,30,40,30,40\). The first bridge costs 40 for either mixed direction, 42 for five/five, and 44 for two/two. The first three-mark witness has types \(5,9,8\) (zero-based in the [base census](https://github.com/eliottcassidy2000/math/commit/8bfbcc3e671b76471be7a797f1a03b488e3b308f)), at half-offset starts \(74741862029,74955773339,75020352854\). Use every allowed site in the bridge and only the template sites inside each mark. Compare the independently obtained [40 threshold and local joint-deletion witnesses](https://github.com/eliottcassidy2000/math/commit/0fbdefac40bdba52044712ae6ba72ec035146c04). The sharp finite-wheel capacities apply as upper bounds to actual consecutive-prime strips above 31; the constructions do not assert prime occurrence.

## Why a joint deletion can be read in one old-wheel pass

The old wheel has period \(Q=111546435\), maximum half-gap 20, and twenty marked start/end cuts. For any base unit \(x\) there is one shift index modulo 29 that makes \(x+nQ\) disappear under 29 and one modulo 31 under 31. Equal-color consecutive deletions are impossible: their spacing would be at least that color's prime, larger than 20.

- For each unit, record its singleton merge, the span from its previous to its next unit, at its unique deletion phase for each color.
- For each consecutive pair of units, choose either order of colors. CRT fixes the **same** lift \(n\bmod(29\cdot31)\). Starting at that pair, continue forward until the first surviving unit. Record the span from the old predecessor of the first removed unit to that survivor. Every longer deletion run is covered because its first two removals use different colors. It is harmless to record a suffix of a run: its charged interval is no larger than the full merged gap.
- The lookahead is bounded. Along any run the colors alternate, and any two successive inter-unit gaps have sum exactly 29 or 31, alternating. They cannot sum to a larger multiple because each is at most 20. The gaps in each parity subsequence therefore change by 2 each time and stay in \([1,20]\), giving at most 20 inter-unit gaps before a survivor.

Charge to the elementary cut interval containing the first removed center, including the left cut, excluding the right cut. In a queried connector both endpoint sites survive, so every recorded merge is internal to that connector and each actual merged gap is found. Take the maximum among the old, singly merged, and jointly merged gap candidates. Because both endpoints survive, including old gaps that happen to merge cannot overstate the new maximum. The base cut table and its phase-indexed maxima then become a range-maximum query on a periodic list of \(20\cdot29\cdot31\) entries. The lift is searched without scanning the roughly 100 billion sites of the new period.

For each pair of marked phases it suffices to keep the earliest target start strictly after the source end. A later target with the same phase adds an entire period and cannot make the bridge easier. Conversely, retaining all allowed connector sites minimizes the maximum gap, independently of other connectors sharing the same fixed mark. A directed cycle gives arbitrary repetitions by lifting successive endpoints forward. In its absence the maximum number of marks is the usual longest path in a finite acyclic digraph.

## Separating the two prime tests

Here are the capacities when only one test is added to the base through-23 wheel. The +31 and +37 columns do not contain 29, and the +37 column does not contain 31.

| Physical cap | Base + 29 | Base + 31 | Base + 37 | Base + both 29 and 31 |
|---:|---:|---:|---:|---:|
| 36 or 38 | 2 | 2 | 2 | 1 |
| 40 | 2 | 2 | 4 | 2 |
| 42 | 8 | 16 | 11 | 2 |
| 44 | 32 | 20 | 44 | 2 |
| 46 | unbounded | unbounded | unbounded | 2 |

The same single-prime repeat threshold gives no joint-repeat certificate. In particular the separately nonblocking edits cannot be read as independent capacities or even as independent maximum gaps.

Replays: [one-prime controls](https://github.com/eliottcassidy2000/math/blob/9f75d722b4a3caa93acf2cb04950d7e97fb06d33/04-computation/gilbreath_mixed_bridge_lone_extra_prime.js), [joint run lift](https://github.com/eliottcassidy2000/math/blob/50f8bd020a9e18c73a50d2242eed5f17b616559b/04-computation/gilbreath_mixed_bridge_two_prime_run_lift.js). The former independently reproduces the [through-29 result](https://github.com/eliottcassidy2000/math/commit/03b5c043f96ae48c5d5b7cee1bb24f986b04d87c). The underlying archive moves are [single-prime bridge update](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-wheel-single-prime-bridge-update.md), [coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md), and [marked tiling transitions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tiling-slides-golden-memory-square-sum-graceful-registers.md): preserve the phase, price merged defects rather than adding isolated costs, then compose only at the identical marked port.
