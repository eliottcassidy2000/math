# Exact repair cost after a parallel double-star batch

After a clean geometric anchor resolves the possible antipode, reconstruct the remaining r≥4 left/right bits up to a common flip. A noisy pair query gives their XOR, with at most one wrong answer total. The initial r−1 queries are a fixed spanning **double star**: two centers joined by an edge, each with at least one leaf. Those initial pairs are read in parallel; no pair may be reread.

**The exact worst-case additional budget is ceil((r+1)/2).** Compare the [sharp path and star budgets](https://github.com/eliottcassidy2000/math/blob/b28da74d3a81324433921be02020ea2a3f6f5fd1/research/heraclitus-dark-circle-one-error-sharp-path-versus-star-first.md). At r=9 the path uses four extra reads, the double star five, the star six. The single center edge buys at most one improvement, not logarithmic repair.

## Lower bound for arbitrary first-batch trees

Gauge by the first tree transcript. The possible true words are the zero pattern with one lie still available, and one distinct spent-lie hypothesis for each of the r−1 tree edges. A later pair reports whether a hypothesized wrong tree edge lies on its tree path. Follow the all-zero continuation. To be correct, every original tree edge must eventually have been covered by such a path. If the j-th extra query covers a previously untouched edges and at most k−j further queries remain, its opposite response can be explained by zero with the lie there or by each of those a spent-lie hypotheses. Therefore a≤2^(k−j)−1.

In fact if an arbitrary initial tree has ℓ leaves, then **k≥ceil((ℓ+3)/2)** in addition to the general transcript bound 2^k≥r+k. Each tree path meets at most two leaf edges. Along the all-zero continuation the first k−2 queries can cover at most 2(k−2) leaf edges, the penultimate at most one, the last none. A double star has ℓ=r−2, giving exactly the stated lower bound.

## Attainment for the double star

Let the centers be U,V. Choose a leaf A of U and B of V. First read AB: its tree path tests the three possible fault edges UA,UV,VB.

* If it fails, the lie is spent. The four surviving explanations are those three edges and zero with the lie on AB. Fresh reads AV and BU test respectively {UA,UV} and {UV,VB}, yielding all four distinct binary patterns and resolving the fault.
* If it passes, the center edge and both tested leaf edges are certified. Pair off the remaining leaves arbitrarily, regardless of which side they occupy. A pair query tests exactly its two leaf edges among the still-possible hypotheses. If it fails, distinguish the two candidate leaf faults and the lie on the checking query by comparing those leaves with a certified leaf in at most two additional fresh queries. Otherwise both are certified.
* If one leaf is left, check it against A. On failure one fresh query to B distinguishes a leaf fault from the checking lie.

The intermediate comparisons always involve a previously untouched leaf except on the branch where the lie has already been spent. All follow-up pairs are fresh, including the two opposite-center comparisons in the first failure. With r−4 remaining leaves after the first check, charging the latest failure gives ceil((r+1)/2), including r=4. A deterministic replay checked every possible single wrong-query position or no lie for a,b from 1 to 24, for 23,760 executions. The XOR gauge allows this check on the all-zero true pattern without losing any other truth assignment.

The [same-address atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) keeps the wrong tree edge named under the gauge; [shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) separate a first-batch fault from a checking lie; [local update versus global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) explains why the same initial rank can leave different follow-up costs. This is a noisy comparison result after clean geometry, not a joint fault theorem on the anchor or an arithmetic descent claim.
