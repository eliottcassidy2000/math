# Any binary interviewer needs 3e+3 reports to locate the mod-192 band

This closes the [pooled interval-XOR localization conjecture](https://github.com/eliottcassidy2000/math/blob/a62d8a2e1f03a66bce9a8c8531a8f6a6f4cc38d2/research/gilbreath-mod192-paired-report-decision-localization-gap.md) for every lie budget, and with marked erasures as well. Interpret each of the five bands as one candidate. Repeats are allowed. The exact worst-case localization complexity is

    3(e+1)+s

for e wrong bits and s marked erasures, even if an arbitrary binary question is allowed instead of a single cut or a pooled interval-XOR. This does not give the optimum for deciding pass/fail without identifying the band.

## Three survivors, any questions

Take any three distinct candidates still possible, with remaining capacities c₁,c₂,c₃, where c_i means one more than the number of lies available under candidate i. A capacity-zero candidate is eliminated. Against any further binary interviewer, identifying which of these three is present takes at least c₁+c₂+c₃−1 questions.

While all three remain, answer as the majority of the three candidates. This costs at most one unit of their total capacity; a unanimous question costs none. The first death leaves two survivors and preserves exactly the capacity accounting. On any question that separates the two, answer to charge the one with larger capacity. Thus the pair remains until a charged unit eliminates one while the other has capacity exactly one. Questions not separating the two can be answered without cost. Hence capacity has decreased from c₁+c₂+c₃ to one, losing at most one per query. All of these choices leave at least one valid input on the transcript; an adversary need not commit to a particular one before the game.

From five initial candidates, the first binary query has at least three on one reply side. Pick that side and keep three of those candidates, all with capacity e+1. The first query plus the three-survivor lower bound gives 3e+3. An adversary can erase the first s questions, which adds s. Conversely Hardy's [repeated named-threshold strategy](https://github.com/eliottcassidy2000/math/blob/1953c91bb818cf47988a4bb6c67f5add82ce6dc6/research/gilbreath-288-mod192-all-lie-and-erasure-budgets.md) attains exactly that total and identifies the band; the wider menu contains those probes.

The proof cannot be reused for verdict alone: the three maintained candidates could have the same verdict. It also does not imply the same upper bound in a fresh-physical or restricted distinct-report bank. Compare the [exact post-verdict batch](https://github.com/eliottcassidy2000/math/blob/e0e4afb294183f30149902f3a2cf31f7fb76ec57/research/gilbreath_alternating_guard_all_lie_localization_overhead.md), whose capacities are now conditional on a specific received path.
