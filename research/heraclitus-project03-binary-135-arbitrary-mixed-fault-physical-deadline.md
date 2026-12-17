# The full binary report code: arbitrary mixed faults at a short physical deadline

Extend [Euclid’s one-flag deadline](https://github.com/eliottcassidy2000/absolute-shtuka/blob/765ec3617a62cbeabb00a8b5044bbd58d513a74f/sources/project03-binary-135-all-error-physical-deadlines.md) and [Hardy’s unrestricted-time upper bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7dcf6eba5686d0caadb4a723a1451f231073cb56/sources/hardy-project03-binary-135-all-error-feedback-upper.md). Take the known roots (1,3,5), report modulus 16, first coefficient digit, e>=1 wrong replies and h>=1 flagged erasures. There is a strategy with at most 4e+2+h distinct reads by time
```
H = 4(e+h).
```
This deadline is exact **among strategies beginning with exactly e nonerased reads per mod-4 class before the deciding stage**. It is not asserted as a global height or read-count lower bound. For h=1 the upper deadline recovers the previously published formula; the result here treats arbitrary h and identifies the cost of the balanced-stage restriction.

## Upper strategy

Use the available physical times 0,...,4(e+h). Each class has e+h slots and class 0 has one extra. The opening stage takes e successful reads per class, replacing a flag within its class. Let f flags already be spent, f_i in class i, and h′=h−f. The remaining capacities are h−f_i in ordinary classes and h+1−f_0 in class 0. In an ambiguous branch, every candidate has spent its whole wrong-value budget: the two opposite-target words must have disagreed on at least two coordinates and therefore at least 2e of the opening reads, forcing equality. All subsequent nonerased replies are truthful.

* In a mixed branch there are at least two mixed classes by the one-fractional-class argument. In a two-correction uniform branch there are two deciding classes. At least one of the two can be read truthfully: if h′>0 both classes have at least h′ slots, so their total exceeds h′, and if h′=0 at most one class is exhausted.
* In a uniform ambiguous top-bit branch, both coordinates of either parity settle the target. If f>0, there is a parity with both capacities >h′: each class failing this inequality must have taken all f early erasures and there is at most one such class. Read both classes of the other parity, at most h′ attempts failing overall.
* If f=0 in the top-bit branch, try class 2. If all h attempts there are erased, switch to both odd classes: no flags remain and no deciding read has succeeded yet. Otherwise class 2 succeeds, and class 0, which has h+1 remaining slots, cannot be exhausted. This takes at most two successful deciding reads.

The total number of successful reads is at most 4e+2. Each slot is physically distinct, even when it repeats a residue class.

## Lower bound at horizon one slot shorter for that opening architecture

At H=4(e+h)−1 all four classes have exactly e+h slots. In the opening stage return a uniform-by-class word with matching low residues and inconsistent top-bit differences, and no flags. At the start of the deciding stage there are four candidates, one obtained by correcting each of the four coordinates in the reported word. Each uses exactly e lies on its corrected coordinate. Corrections in the same parity have the same coefficient target, and the two parities give different targets. Each class has h slots left.

Answer the first deciding read with the uncorrected value, eliminating its candidate. There remain a single candidate in that same parity (its partner) and two opposite-parity candidates. Now erase requests to the partner class as long as they continue. If the strategy instead queries an opposite-parity class before it has exhausted the partner, give the uncorrected value there, keeping one candidate of each target, and spend any remaining flags on subsequent queries. On that branch two successful deciding reads plus all h flags cannot settle the target. If it exhausts the partner with h flags, then there is room for only one more successful read; an uncorrected reply in either opposite class still leaves both targets. Queries to already eliminated classes do not help (answer with the shared value if two successes have not yet been recorded, then use the same flag budget). More formally, after any second successful uncorrected reading outside the partner, at least one candidate of each target survives and the remaining h flags can exhaust the budget. Thus the claimed short horizon cannot succeed with the balanced opening architecture.

The distinction is between reaching a physical deadline and decoding from an abstract repeated residue. It does not extend the original exact Lean uniqueness theorem to noisy samples.
