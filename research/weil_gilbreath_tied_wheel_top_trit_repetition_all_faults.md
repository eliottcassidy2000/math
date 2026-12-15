# All-fault repeated reads for the tied-chamber top-trit test

The [actual tied chamber](https://github.com/eliottcassidy2000/math/blob/1697681ddbba0ee2189090e094be7e2790702ef9/research/gilbreath-tied-wheel-top-digit-probes.md) reduces, after fixing the lower word, to two independent ternary check triples. In each triple its three digits sum to zero, and the target is equality of one designated digit from each. The other labels are irrelevant. The cited theorem counts **distinct** raw labels. If physical positions can be read again and faults are instead charged to individual reports, the exact budgets are
```
e wrong replies, s marked erasures:
adaptive 3e+2+s,   fixed 2(2e+s+1).
```
These bounds do not assume that a wrong report is still a valid trit; an out-of-alphabet nonerased reply can be mapped to a trit. No persistence across repeated queries is allowed.

## Every fixed bank, including backups

Give the primary and two auxiliary digits in triple i read multiplicities x_i,y_i,z_i. The whole bank works exactly when
```
x_i + min(y_i,z_i) ≥ 2e+s+1      for each triple i.
```
Indeed, to change a designated trit one must also change at least one auxiliary in that triple. Changing it and either selected auxiliary is always possible by equal and opposite increments. Fix the other triple to match one of the designated values, giving a passing/failing pair with exactly that report distance. Conversely every opposite-verdict pair changes a designated digit somewhere, so the conditions guarantee their full report distance. They force total cost at least 2(2e+s+1), achieved by repeating only the two primary digits. Reading backups can give different inventory, not a smaller fixed budget.

## Adaptive upper and lower bounds

Ignore marked erasures by retrying, costing at most s extra. Without erasures, start with e+1 reads of each designated trit. Let n_x,m_y be the two histograms of replies. A hidden pair (x,y) remains possible iff n_x+m_y≥e+2, since the discrepancy count is 2(e+1)−n_x−m_y. At most one side has more than one feasible trit: otherwise both second-largest counts can be paired with the largest count on the other side, and adding those inequalities would require at least 2e+4 replies rather than 2e+2. If one side is ambiguous, the other trit is now fixed. Compare that value against the remaining side, treating all different trits as a single verdict. For distinct competing trits their discrepancies from the first e+1 replies on the ambiguous side sum to at least e+1, because their multiplicities sum to at most e+1. Their two residual lie allowances therefore sum to at most e−1. Use the larger residual allowance among the unequal-trit possibilities and min over earlier discrepancies. A further at most e reads of that digit separate the two verdicts, by the ordinary asymmetric two-hypothesis distance test. This gives 3e+2.

For necessity even with the backup menu, follow the honest transcript of one fixed passing word. Define the exposure of a triple as its primary read count plus the smaller auxiliary read count. On that transcript a rejecting variation that changes only the primary and the less-read auxiliary remains possible until exposure exceeds e. Stop the prefix at the **first** time either triple reaches exposure e+1. The other has exposure b≤e, and the total prefix length is at least e+1+b. Choose the rejecting alternative differing from the passing word precisely at that other triple's primary and less-read auxiliary. The honest history spends 0 lies on the passing hypothesis and b on the rejecting one. For the rest of the transcript an adversary can split each differing response between them, for 2e−b more differences while keeping both feasible; on identical responses it answers honestly under both. At least 2e+1−b further reads are needed. The total is at least 3e+2. Erasing the first s reads forces the additive s lower bound.

The raw-digit model here still ranges over the residue alternatives of a fixed consecutive-prime chamber; not all modular alternatives are asserted to occur as prime tuples. The result is a report-fault budget, not a prime-gap or saturation theorem.
