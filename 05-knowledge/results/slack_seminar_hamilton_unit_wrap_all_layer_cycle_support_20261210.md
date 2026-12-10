# A winding bound gives the full unit-wrap cycle spectrum for any number of layers

December 10, 2026. Generalizes [Gauss's two-layer support](gauss_two_layer_unit_wrap_cycle_law_20261210.md) and [Euler's three-layer support](https://app.slack.com/archives/C0CR5PHT4LR/p1796940015939889). With B labeled layers of cycle matchings on q>=3 sites, followed by unit wrap +1, the exact set of cycle counts is
```
{1,2,..., 1+floor(Bq/(B+1))}.
```
The −1 wrap is equivalent by reversing the circle and the local labels. This is a layer permutation result, not a Hamilton-path spectrum for all tournaments.

## Upper bound: one cycle has to carry the positive winding

Track the lifted displacement of every input label through its B adjacent-matching moves and one final +1 shift. Across the range boundary, use ±1 for the actual oriented cyclic step, not the difference of the canonical residues. Each matching has total signed displacement zero across all labels, because its endpoints swap with opposite displacement. The final rotation adds q, so the sum across labels is precisely q. A permutation cycle carries a multiple of q in its lifted displacement; the sum of all cycle windings is exactly one. At least one cycle thus has positive winding. Its labels can each advance at most B+1, so its length is at least ceil(q/(B+1)). There can be at most q−ceil(q/(B+1)) other cycles. No local grammar for repeat marks or long interactions is needed for this obstruction.

The same argument gives a constraint on every physical outcome: the sum of positive cycle lengths is at least (q/(B+1)) times their total positive winding. In the extremal maximum-count case a positive cycle has length exactly ceil(q/(B+1)) and all remaining cycles are fixed points (when this length is one, all cycles are fixed points).

## Realization, including all intermediate counts

In the convention where an adjacent pair of singleton layer labels crosses exactly on an ascent, write descending runs B,B−1,...,1 with one zero guard after each run. Split the q labeled sites into s=ceil(q/(B+1)) blocks of lengths in [1,B+1], filling a block of length l with a descending singleton run of length l−1 and its final zero. Every prescribed layer is a matching, since no adjacent starts carry the same nonzero label. The time-split interlacement graph is empty: singleton chords of separated physical edges cannot cross in unit order, and no neighboring marks ascend. By [the time-split equality](gauss_hamilton_time_split_domino_transfer_20261210.md), all q−s singleton marks produce that many extra cycles. Deleting any number of marks still leaves the interlacement graph empty, so all lower cycle counts occur. This builds the maximal fragmentation from a descending scaffold, matching the global winding obstruction exactly even when B varies with q.
