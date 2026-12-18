# The two-error adaptive pair budget has only constant overhead

After a clean anchor, let r be the number of unresolved side bits up to a simultaneous flip. With at most two wrong extra comparisons and no pair reread, the worst-case budget D(r) satisfies
```
ceil(3r/2) ≤ D(r) ≤ ceil(3r/2)+5    (even r≥14),
ceil(3r/2) ≤ D(r) ≤ ceil(3r/2)+8    (odd r≥15).
```
This removes the logarithmic correction in the [Möbius-ladder construction](./dark-circle-adaptive-two-error-mobius-ladder.md). The lower bound is the same truthful-transcript 3-edge-connectivity argument. The additive constant is not asserted optimal.

## Choose two differently ordered cycles

For r=2k use two copies of Z/k. Query the ordinary ±1 cycle on the first copy, the ±s cycle on the second, and all k cross-copy matching edges. Choose s a unit mod k, not ±1; such an s exists for k≥7 (the only positive integers with φ(k)≤2 are 1,2,3,4,6). This cubic bank uses exactly 3r/2 comparisons.

Every nontrivial cut of size three is a singleton star, and every cut of size four isolates an adjacent pair, up to complement. To see this:
* If just one cycle splits, the other cycle lies on one shore. Each marked vertex on the opposite shore costs a matching edge in addition to at least two crossings on its cycle. A cut of size ≤4 therefore has at most two vertices on that shore, which must be consecutive if there are two.
* If both cycles split, each contributes at least two crossings. At total size ≤4 both contribute exactly two and no matching edge crosses, so the selected indices agree in the two copies and form a proper interval in both the ordinary and stride-s orders. For an ordinary cyclic interval of h vertices, the stride-s crossing count is 2 min(h,k−h,s,k−s), for 1≤s≤k−1. Since s is not ±1, crossing count two forces h=1 or k−1; after complement the cut is exactly one cross-copy matching pair.
* If neither cycle splits, a nontrivial cut costs k>4 matching edges.

This proof uses only consecutive interval overlap on a cycle; no graph-search assumption is needed.

## Decode with at most five extra reads

Enumerate bit-word candidates whose answers in the first bank are at Hamming distance at most two from the reported answers.

If one candidate has distance zero, it is unique. If a candidate has distance one, its discrepancy edge uv is known, and every alternative is obtained by flipping u alone or v alone, because all 3-cuts in the initial graph are stars. At most one lie remains. A comparison from u or v to any other label tests just its flip indicator relative to the chosen candidate, because all other bits agree among candidates. Read each of the two indicators twice using distinct fresh pairs. If the copies disagree, the error is spent, so one additional fresh comparison resolves that indicator. There are enough untouched pairs at each vertex because its first-bank degree was three and uv itself was already in the first bank.

If all candidates have distance two, no lie remains. Fix one candidate with discrepancy pair E. Every other candidate differs on a 4-cut containing both edges of E, and thus flips only an adjacent pair. If the two edges in E are disjoint, each endpoint of that adjacent pair must come from a different edge of E, giving at most four alternatives. If E has a common endpoint, either the flipped pair contains it (at most three choices) or consists of the two other endpoints (at most one). So at most five candidates survive. The complement of the initial cubic bank is connected (minimum degree r−4≥r/2 here). Hence two distinct remaining words must disagree on some pair outside the first bank. If both agree with all additional answers already read, that pair is still fresh. Choose it to eliminate at least one candidate; four such comparisons suffice.

For odd r, run the even bank on r−1 labels, then compare the last one with any five of the recovered labels and take the majority. Allowing all two errors in the last five comparisons is safe, yielding 3(r−1)/2+5+5 = ceil(3r/2)+8. The result is for the binary comparison phase after trusted anchor reads, with arbitrary locations of the two wrong answers in that phase.
