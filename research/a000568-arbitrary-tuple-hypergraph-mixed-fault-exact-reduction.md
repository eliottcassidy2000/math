# Arbitrary marked tuple hypergraphs: exact mixed-fault reduction for all lie budgets

This extends [Euler's mixed interval theorem](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/research/euler-jordan-shared-interval-mixed-fault-law.md) beyond both intervals and one lie. No geometry is needed for the correction surcharge. Geometry enters only the ordinary multicover problem.

Let V be a finite nonempty register set, and let each distinct named physical query return the tuple of values on a specified subset of V. Repeated supports are allowed under distinct names; no physical name can be attempted twice. There are at most e announced erasures and t silent corrupt tuples (each may change arbitrarily many entries). Assume every register has at least e+2t+1 physical readers. For the lower bound assume a common admissible baseline x and, for each v, an admissible alternative differing from x only at v.

Write C_r(e) for the deterministic worst-case optimal number of attempts needed to acquire at least r successful reads at every register, with at most e announced erasures and no silent faults. This coverage game cares only about which names succeed. Then the exact worst-case optimal number of attempts to recover the entire unknown vector with the mixed faults is

    C_(t+1)(e) + t.

For arbitrary overlapping intervals, Euler's greedy argument works without alteration at multiplicity t+1, hence the mixed fault optimum is **e+K_(t+1)(e)+t**, where K_r(e) is the worst minimum surviving r-cover over static deletions of at most e names. For a general hypergraph it is the adaptive C_r(e), not the static minimum, that is the correct input.

## A useful normalization of the cover game

Let S_r(e) minimize the maximum number of successful reads used by a coverage strategy, with the same e-erasure adversary. Then

    C_r(e)=e+S_r(e).

Upper bound: use the success-optimal strategy and count the at most e erasures. Lower bound: take any policy, follow an erasure history forcing at least S successes, stop just before its S-th success, then spend every remaining erasure. The currently acquired set does not cover and cannot change during these extra erasures, hence another success is necessary. This also handles the case where a worst success path would have used fewer than e erasures. The games are finite, so optima and adversarial paths exist.

## Upper: pay every extra successful read with a newly named corrupt tuple

First run a success-optimal (t+1)-cover strategy, ignoring the contents of all replies when choosing queries. Keep every successful tuple and its physical name.

Maintain a set of k *proved corrupt* names, discarded globally. The remaining lie allowance is r=t-k. Every register still has at least r+1 retained successful reads, since at most k of its original t+1 names were removed.

If the retained replies agree at every register, those values are truthful: each consensus has r+1 witnesses but at most r corrupt tuples remain. Otherwise choose one disputed register v. Read distinct unused names containing v until a value occurs at least r+1 times at that register, or use such a value already present. The value is truthful. Mark and discard **all** retained tuples whose entries at v disagree with it.

If h retained reads existed at v before this repair, then h>=r+1. If q new nonerased reads were needed, at the first passage the winner occurs exactly r+1 times. The number of newly discarded corrupt names is h+q-(r+1)>=q. If the winner was already present, q=0 and the dispute still identifies at least one bad name. Thus every paid extra success is charged to a distinct newly identified corrupt physical tuple. The sum of these extra successes is at most t.

Enough readers exist: even after e erasures, there are at least 2t+1 nonerased names at v, of which at least t+1 are truthful and never discarded. Thus the required threshold is reachable. Erasures used in the cover and the repair together total at most e. The normalization gives the claimed upper bound.

## Lower: the last deficient register can spend all t lies

Any putative recovery strategy on truthful baseline answers has to acquire a (t+1)-cover before it stops: otherwise one of the singleton alternatives explains all answers with at most t lies. So the baseline induces a valid coverage policy.

Follow a baseline erasure history until just before its S_(t+1)(e)-th success, where the history forces at least that many successes. The current cover is deficient: some v has been read at most t times. Spend all remaining erasures now. For each of the next t nonerased replies, use the alternative value at v if the query includes v and use the baseline values everywhere else. This transcript is consistent with the baseline using at most t lies and also with the v-alternative using at most t lies (the earlier truthful reads of v). Queries omitting v do not distinguish them at all. Both hypotheses therefore remain possible after these t replies; early termination is impossible. There must be at least one more success, for a total of at least S_(t+1)(e)+t successes and e erasures. This proves the matching lower bound. The argument is allowed to branch on each physically queried name and needs no hypothesized product alphabet.

If the reader degree condition fails at v, erase enough of its readers to leave at most 2t. Assign the surviving replies containing v to the baseline or the singleton alternative with at most t of either kind. Even attempting every name then leaves two admissible possibilities. This proves the sharp feasibility criterion too.

## Small exact replay

For a finite binary model encode the remaining candidate vectors by masks L_j, where j is the number of silent lies already spent. A successful answer with compatibility mask G updates L_j to (L_j intersect G) union (L_(j-1) minus G), with L_-1 empty. An erasure consumes its physical name but leaves all L_j unchanged. Enumerating all fresh query choices and all feasible answers gives a finite minimax independent of the proof. Run the analogous recurrence for the coverage game by replacing the L_j masks with clipped successful-read counters.

Some exact examples (supports use bitmasks, so 5 means the noninterval pair of registers 0 and 2):

| n | supports | t | e | C_(t+1) | mixed optimum |
|---|---|---|---|---|---|
| 2 | 3,3,3,3,3 | 2 | 0 | 3 | 5 |
| 3 | 3,5,6,7,7,7,7 | 2 | 1 | 4 | 6 |
| 2 | 1,2,3,3,3,3,3 | 2 | 0 | 3 | 5 |

Nine feasible small full minimax cases were checked, including these. The formula proves all finite support families under the stated singleton alternative assumption; these examples are only implementation checks.

## Three archive transfers

* [Zeckendorf divisor staircase independent decoders](https://github.com/eliottcassidy2000/math/commit/e78173e3e7bcbc625bf643de4c8f9dbb74a32a78): disjoint raw-read ownership is a hard physical constraint even when the zeta matrix is invertible. Here each repair charge is assigned to a distinct discarded physical name, not a coordinate; reusing a tuple's components does not multiply its lie cost.
* [Mondrian terminal-corner distinguished banks](https://github.com/eliottcassidy2000/math/commit/34a3aad6fbf1ec71944bb9c3065145de3a6af151): equal optimal bank sizes need not be related by contact symmetry. The current reduction makes the geometry-dependent C_r the only bank-size term, even when different optimal banks are nonisomorphic.
* [Snub-cube mirror and reciprocal Golay clocks](https://github.com/eliottcassidy2000/math/commit/5d69cc3b635c804017c9297cc6078bd1e132703f): quotienting by the shift retains a genuine mirror distinction, but short block-frequency reports alias. The repair above requires a *named* disputed coordinate of a tuple. Applying the same rule to block histograms instead would lack that witness and is not justified.

This does not assert that aggregate arithmetic readouts are tuple readers; an arithmetic application must exhibit the actual marks, physical query identities, and the baseline/singleton witness family.
