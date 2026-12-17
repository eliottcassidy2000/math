# Two-fault parity audits are disjoint difference packings

The [one-fault audit](https://github.com/eliottcassidy2000/abstract-structures/blob/3d3c1f292fff7ace967b306f16c846756c0287df/concepts/exact-vs-noisy-traces/grounded-parity-components-exact-one-error-audit.md) allows distinct check labels to be reused across components. Two corrupt physical reports require a different packing. Consider independent row blocks of known parity (no free coordinates); observe every original row once and add r independently readable linear parity reports. Either kind of observation may be corrupted. Subtract the known parity phases. Let v_i in F₂^r be the check label of an original row.

**Exact criterion.** For every unordered pair of distinct rows in the same block, take its difference v_i+v_j. The whole collection of these differences, across all blocks, must consist of distinct vectors of weight at least three. This criterion is necessary and sufficient for correcting up to two errors. Thus
```
sum_blocks binom(size,2) ≤ 2^r − 1 − r − binom(r,2).
```
A singleton block may simply be omitted as a known value.

The augmented code has its original block parity checks plus the identities defining the r fresh reports. Two faults are correctable iff its minimum distance is at least five. Any nonzero code difference changing at most four total observations has to change an even number of originals within every block. If precisely two originals change, they form a within-block pair and the compound part is exactly the pair label, so weight at least three is required. If four originals change, they form two disjoint within-block pairs; their labels must not cancel. A collision for two pairs sharing one row would force the third pair between their two other rows to have zero label, already excluded. This proves the criterion including faults on the compound checks themselves.

## Exact schedules for short blocks

A size-two block uses any one allowed difference, for example by assigning labels 0,d. Thus for an arbitrary number P of size-two blocks, the exact check budget is the least r with P≤2^r−1−r−binom(r,2). A size-three block uses exactly one disjoint triple {a,b,a+b}, with original labels 0,a,b. The distinction is structural: a size-three block needs a binary line in the available high-weight vectors, not merely three spare labels.

For r=3 or 4 no such line exists: at r=3 only one label is allowed, and at r=4 two different labels of weight three sum to weight two while adding the weight-four label to a weight-three label gives weight one. The capacities for pairs alone are respectively 1 and 5.

For r=5 or 6 the exact region for P pairs and L triples is respectively P+3L≤16 or P+3L≤42. Decimal integers below encode binary check-label vectors. At r=5, the following five disjoint lines leave one spare weight-at-least-three vector:
```
(7,25,30) (11,22,29) (13,23,26) (14,21,27) (15,19,28)
```
At r=6, these fourteen disjoint lines partition the available vectors:
```
(31,35,60) (21,47,58) (14,55,57) (15,19,28) (11,39,44)
(22,43,61) (27,42,49) (13,54,59) (7,50,53) (23,41,62)
(25,38,63) (26,46,52) (29,37,56) (30,45,51)
```
Choose L whole lines and use any P remaining vectors for pairs. Independently replayed the original-plus-probe syndrome for every error set of size at most two in the full five-line and fourteen-line banks (211 and 1177 distinct syndromes). Beyond these lengths the exact mixed problem is the stated packing criterion, not an assertion that counting capacity alone always suffices.

This applies to truly independent known-parity block models, such as conditional ungrounded read-two components. A Gilbreath trace with extra constraints can have different optima. The theorem audits observations, not future prime gaps or deterministic Liouville signs.
