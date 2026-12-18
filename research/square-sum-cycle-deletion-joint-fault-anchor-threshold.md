# A wrong read plus an erasure needs one more anchor at size 33

In the [cycle-deletion promise](./erdos-square-sum-cycle-deletion-two-touch-anchor-threshold.md), the hidden path deletes one of m edges of a known Hamilton cycle. A query XORs one or two distinct physical edges; no mask can be repeated and each edge can be touched at most twice per execution branch. Replace the earlier one-lie guarantee by **one wrong bit and one known erasure**.

The exact required anchor count is ceil(m/2), and the exact worst-case read count is 2m, for adaptive as well as fixed protocols. Here anchors are known noncycle edges. In the square-sum graphs on 32,33,34 sites the anchor counts are 14,16,18, so the first two fail and size 34 attains 68 reads on this promise.

## Adaptive lower bounds

As before normalize the truthful reply to one precisely when the deleted cycle edge belongs to the query. On an all-zero prefix, a query cannot pair two cycle edges. Each of the proposed pair has been touched at most once or else the cap already forbids the query. Both candidates can explain the previous zeros, using at most one lie each. Answer one at their paired query (true for both). On future disagreements, answer in the direction opposite to the single touched candidate. That candidate has at most one remaining touch minus its earlier touches, so this cannot overspend either world's remaining lie budget. Equal replies satisfy both, and produces a common transcript. The contradiction uses no erasure.

Now run the all-zero branch without erasures up to the first moment when exactly one deletion z would remain. The winning test is the second read of another edge i. The other m−2 cycle edges have already been read twice, while z has been tested 0 or 1 times. Instead of giving zero at the second test of i, return **erased**, then answer zero forever. The i-world can explain the transcript by its one lie at the first i-test plus this erasure; i's touch budget is exhausted, so it remains possible. The z-world can explain the same transcript until it has been touched twice. Thus any successful protocol must hit that second touch of z on this branch. No other cycle edge is still available to pair with z. The resulting branch has exactly two required touches of every cycle edge, each on separate queries. Each pair of queries for a given variable needs at least one distinct physical anchor use to avoid repeating the singleton. An anchor supplies at most two uses. This proves both adaptive lower bounds.

## Matching fixed bank

Ask every singleton once, then XOR each variable with an assigned anchor once, assigning at most two variables per anchor. Any two different deletions disagree on four answers, enough for one known erasure and one arbitrary wrong bit. This uses 2m reads and ceil(m/2) anchors. With two touches no protocol can handle any budgets with 2e+s≥4: a pair of deletions differs on two physical edges, so its two worlds disagree at most four times along a common adaptive transcript. Erase enough of those disagreements and split the rest between the worlds' error budgets. This explains why the new guarantee is maximal for the one-wrong-bit case.

## Size 34 witness

Close the following order back to its first entry:
```
1,8,28,21,15,10,26,23,13,12,24,25,11,14,2,34,30,6,19,17,32,4,5,20,29,7,18,31,33,16,9,27,22,3
```
It contains every vertex 1 through 34, and each adjacent sum (including closure) is a square. Counting every allowed pair 1≤x<y≤34 gives 52 edges, of which 18 are anchors. This result does not recover arbitrary Hamiltonian paths in the full graph. The impossibility at 32 and 33 does transfer to the full family, since it applies already to a subset.
