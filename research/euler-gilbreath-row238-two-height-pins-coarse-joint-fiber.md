# Two early height pins in the row-238 Gilbreath cone

At zero-based row-238 start 10,654,863, keep the owner only as an unknown odd value ≤117 and allow each even sibling to vary independently by ±2 in height, truncated at zero. Two exact sibling heights recover apex one: rows 28 and 29 are both height 2. An exact-suffix-only strategy needs 210 heights. Here is the joint check against the original [eight-prime coarse observer](./gauss-row238-full-sixteen-million-eight-prime-zero-delay.md).

Write the odd value as 2q+1 and the even sibling as 2s. Their difference folds q−s by f(x)=x for x≥0 and −x−1 otherwise. If q∈[l,h] and s∈[a,b], its exact image is the integer interval obtained by folding [l−b,h−a]: endpoints give the maximum, and the minimum is zero if the interval meets −1 or 0, otherwise the smaller folded endpoint. Keep for each resulting interval the cheapest sequence of pinned/unpinned choices. Independence of the unreconciled siblings proves this dynamic program exact. At this cone, starting with [0,58], the interval just before row 28 is [0,2]; the two actual pin values s=1 send it to [0,1], then {0}. Later nominal-zero siblings preserve {0} even when uncertain. The dynamic program finds optimal cost two. With only the last k entries exact the first successful k is 210.

## Exact joint replay on the coarse histories

Sieve consecutive half-gaps after prime 3, using the band encoding from the eight-prime observer. Define lo=x if x<3 and otherwise lo=3+4 floor((x−3)/4)+((x−3) mod 2); the upper endpoint is lo+2 unless x<3. Propagate possible prime positions starting from 3, permitting p→p+2x for either endpoint x and requiring each resulting position to be coprime to every test prime in {3,5,7,11,13,61,809,5897}, except for a test prime itself.

At prefix length 10,654,863 the only reachable position is 191,901,781. Continue through the 239-gap cone of the apex, retaining all histories up to that stop. Its final position is forced to 191,906,263, but it has **442,368** exact coarse histories, and peak simultaneous distinct positions is two. Every gap's parity is fixed by its band, so each history has the same odd-ancestry addresses. On the two sibling cells (rows 28,29) the common left offset is 116: the first uses 29 gaps starting there and the second uses 30.

The reachable starting position at offset 116 is 191,903,893. Online propagation through the 30-gap window gives exactly eight local histories and a single endpoint, 191,904,491. Every local history extends through the whole cone because both boundary positions are forced and the suffix constraints depend only on the position. The eight histories differ only at offsets 132,133,137,138,139,140. An exact observation at any one offset per consecutive ambiguous pair determines that whole pair; choose offsets 132,137,139. The actual half-gaps there are 40,4,17.

```
read at offsets (132,137,139)    height pair (row 28,row 29)
40,4,15                         (0,0)
40,4,17                         (2,2)
40,6,15                         (2,2)
40,6,17                         (0,0)
42,4,15                         (0,0)
42,4,17                         (0,0)
42,6,15                         (0,0)
42,6,17                         (0,0)
```

Thus the original bands force **equality** of the two heights, not their value. The coarse cone has 331,776 histories with pair (0,0) and 110,592 with (2,2); paths share the same prefix and suffix choices, so their multiplicity per local history is equal. If the two pinned positions instead take zero, the independent interval model finishes at [0,2], not at certainty. This does not contradict the eight-prime apex certificate, which uses the actual correlations in the other sibling heights as well.

One exact reading at *either intermediate height* certifies the pair, conditional on the eight-prime histories. If only nonadaptive exact raw half-gaps may be added, the actual pair needs three: deleting any of the three displayed observations allows a failing one-bit change in the table, and the unused three differing coordinates only duplicate one of these bits, while all other local coordinates are constant. This raw-read lower bound is for certifying the **pair**, not for certifying the apex.

To reproduce the local test from the bands, propagate the whole prefix with sets of positions, branching at the two band endpoints. At offset 116 retain the singleton above; enumerate all allowed 30-step paths from it. For heights, take the first 29 or 30 half-gaps and repeatedly replace adjacent entries by absolute differences until one value remains. For the sparse-height test use the ordinary actual prime triangle for the sibling centers and the interval recurrence above. The owner index is 10,654,994. This is a finite adversarial benchmark, not a wider seed certificate or the infinite conjecture.
