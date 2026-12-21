# Row 238: exact optimal sieve robust to losing any one test prime

Kaczynski, 2026-12-21. Extend [Euler's fifteen-prime exact-cone sieve](./euler-gilbreath-row238-optimal-cone-sieve.md). The 239-gap tape can still be recovered when any one test prime is erased, with exact optimal bank sizes. Unlike the checksum construction, these are divisibility tests on candidate site values from the existing coarse bands, not new raw or height observations. All results condition on the fixed left prime 191901781 and the indexed bands in Euler's note.

## Results

* If only *added* test primes may be erased (the original eight are reliable), the exact additional bank size is **32**, and the smallest possible maximum added prime is **11288351**.
* If any one of the original eight or the added tests may be erased, the exact additional bank size is **69**, with smallest possible maximum **63968683**.
* For the two local height pins alone, with the original eight reliable, one added-test erasure requires exactly six added primes, two from each of the three independent wrong-site divisor sets. Two added-test erasures cannot be corrected by any distinct-prime bank in this model, since two of those sets have only two available distinct factors.

For the all-observer erasure case an optimal set is
```
17,19,23,29,31,37,41,43,47,59,67,71,73,79,107,131,167,191,197,241,257,331,379,383,409,439,503,557,571,587,593,643,727,739,907,1361,1429,1439,1447,2131,3067,3581,3821,5011,90053,132623,134293,437137,469207,579773,1004723,1464901,2369183,2628827,2702879,10100117,10100173,11288351,27415177,38380561,38380607,38380663,63967411,63968029,63968039,63968341,63968473,63968537,63968683
```
Together with the original eight tests, this has 77 primes. Direct dynamic replay independently deleting each of the 77 verified exactly one complete history ending at the actual endpoint 191906263 in every case. The right endpoint was not independently assumed.

## 1. Excursion reduction

Write P_j for the actual sites from A and B_j,C_j for the two half-gap band endpoints, using the arrays in Euler's note. For any fixed collection of test primes, the layered directed graph has edges x→x+2b or x+2c at layer j precisely when the proposed new site passes all its test primes. Trim states which cannot extend to the final layer (all final positions allowed). A path differing from the true tape has an *excursion*: a maximal contiguous block of wrong sites, beginning at an actual site, ending at an actual site or the terminal layer. If the terminal site itself is wrong it must be counted in the excursion. Every excursion can be spliced onto the actual path up to its end, so removing all allowable excursions is both necessary and sufficient.

For each wrong excursion store its union S of prime divisors of wrong sites, with the original test primes removed. With all eight tests retained, demand two distinct members of S in the added bank: otherwise an added-prime erasure restores the excursion. With precisely one original prime p removed, store excursions which encounter a multiple of p and demand at least one member of S: the erased prime has already spent the one-erasure budget. Paths meeting two different original primes cannot survive any one erasure and need no further constraint. This procedure accounts for wrong endpoints as well as endpoint-preserving splices.

Under the base eight tests there are 20 excursions, of which 17 are one-site splices. Each of the other three has a divisor set containing one of the one-site sets, so only these 17 demand-two constraints remain. The one-site lists are disjoint except for a shared 19 and a shared 73. Hence the lower bound 34−2=32 is attained by choosing two smallest factors of each set. The site at offset 9 has precisely factors 17 and 11288351, forcing the maximum. This agrees with direct replay under every one-added-prime deletion.

When any original prime may fail, removing each separately yields the following retained minimal demand-one constraints (after dropping strict supersets within that case):
```
removed original prime:  3  5  7 11 13 61 809 5897
minimal demand-one rows:49 11  7  5  2  1   0    0
```
Along with the 17 demand-two rows, this gives a compact 92-row set multicover with 187 candidate primes. In particular if 3 is removed, one wrong-site alternative at offset 228 has only the extra factor 63968683, so no bank of smaller maximum can work even if its cardinality is unbounded.

## 2. Exact multicover lower bound

The following recurrence is exact, with no integer solver heuristic:
```
solve(rows):
    remove satisfied rows
    return infeasible if a row has fewer candidates than its demand
    merge duplicate sets using the larger demand
    discard any row (r,S) dominated by (r',S') with r'≥r and S'⊂S
    force every member of any row with |S|=r; subtract all its hits
    split the remaining incidence hypergraph into connected components
    for a component choose a row with least |S|−r
    branch over every r-subset T of S:
        subtract all hits by T and remove T from every remaining set
        cost |T| + solve(remainder)
    return the smallest branch cost, adding the independent component costs
```
Memoize canonical sorted residual rows. The branch is exhaustive because every feasible bank contains at least one of the chosen r-subsets. Forced choices preserve optima, and components share no candidates, so their optima add. This recurrence gives minimum 69 for the 92-row instance (484 recursive calls,116 memoized nontrivial states in one exact implementation). Cutting off primes at 63968683 still attains 69 (481 calls), and the preceding singleton wrong-site lower bound rules out every smaller cutoff.

Reproduce the row construction without a large history enumeration: forward-build the layer states under each base-test choice, reverse-trim from all terminal states, then for each actual site follow each nonactual outgoing edge until the first return to an actual site or the last layer, collecting its wrong-site divisor set. The base graph has at most two positions per layer; after one base deletion the peak is at most five. This is a finite graph and multicover proof; the independent 77-removal replays verify the reported construction.

## 3. What the large primes mean

The jump from 2,131 for the unprotected exact tape to 11,288,351 for added-test protection and 63,968,683 for all-test protection is not a new information-theoretic obstruction: the same marked error can be killed by a small prime once, but its second prime divisor may be large. Conversely if one base prime is lost a different wrong site can require a large *sole* alternative factor. The [whole-prime erasure work in the atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [K4 independent repair](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), and [Mumford prime-specific comparison](./hodge-mumford-crossed-order-total-ramification-general-cubic.md) all emphasize the actual marked prime factors instead of simply counting redundant reports.

This is a local robustness certificate around the already pinned row-238 cone. The original left endpoint may have depended on the base sieve through a much longer prefix; we do not claim it remains pinned if one of those tests is erased globally. The original apex certificate needs less information than this full-tape recovery, and no infinite Gilbreath conclusion is asserted.
