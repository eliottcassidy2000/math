# Arbitrary wiring makes exact binary open-leg loss NP-complete

The [unrestricted margin theorem](https://github.com/eliottcassidy2000/math/blob/b018c57fe9d14b2ee18018de404ca1b42c4ee8d7/research/moonshine-general-open-leg-smith-via-chunk-transport.md) and [cycle algorithms](https://github.com/eliottcassidy2000/abstract-structures/blob/d27e683020668b1554e011e42060aa51fa9265b3/research/euler-voa-wired-polarization-cycle-rank-carry-dp.md) leave the general wiring case. For a specified allowed bipartite graph, deciding whether an integral allocation has zero binary valuation in its polarization multiplier is NP-complete, **even when every name margin is 4, every leg margin is 1 or 4, and a feasible allocation is guaranteed**. This is a finite combinatorial optimization statement, not a statement about the cost of the [moonshine paper's](https://arxiv.org/html/2612.27814v1) proof.

## Exact-cover reduction

Take an instance of Exact Cover by 3-Sets on 3q elements with m named triples, m>=q, and assume every element occurs (trivial failures can be recognized separately). Make one name row of margin 4 for every triple. The columns (free legs) are:
- one unit column per element, allowed exactly in its containing triples;
- q universal unit columns;
- m-q universal columns of margin 4.

All margins sum to 4m. Feasibility ignoring the valuation always holds: send each element into any containing row, which can receive at most three distinct element units; then fill the residual row capacities from the universal columns, allowing splits.

By the multinomial digit criterion, zero loss at 2 requires every column to add without carries. A column with total 1 or 4 has exactly one nonzero binary digit, hence its flow must lie in a single row. Unit columns have this property automatically. Each unsplit margin-four column fills a whole distinct row. If all m-q such columns are unsplit, just q rows remain for the element units. Since each row is incident to only three distinct element columns, all q must receive exactly their three elements. They form an exact cover; each uses one universal unit in its remaining space. Conversely an exact cover and these filler assignments yield a zero-loss flow. The decision problem is in NP by checking margins and allowed cells and computing the valuation of the integer multinomial (or checking binary carries). No large integers in the margins are needed.

In fact let tau be the minimum number of triples covering the elements, and V the optimal binary valuation for this instance. Then
```
tau-q <= V <= 3(tau-q).
```
Every split column of margin four costs at least one, so if s columns split, at most q+s rows remain to cover the elements. Thus tau-q<=s<=V. Conversely select a minimum cover. Send each element into a selected containing row, put unsplit margin-four columns on all unselected rows, and use the q universal units to fill some of the remaining selected capacity. The residual capacity is exactly 4(tau-q), so the remaining tau-q universal margin-four columns may be filled arbitrarily. Each has valuation at most v_2(4!)=3. This gives the upper bound while preserving all named margins.

## What the two banks distinguish

There is no dense-transport defect in the same numerical margins with all cells allowed: send the universal columns first, then place unit columns in the unfilled rows. The exact-cover obstruction comes entirely from which unit columns can reach which rows. This is the graph-of-permitted-pairs counterpart of the [square/hexagon carry obstruction](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md): a single cycle only needs a carry register, but a general incidence board can encode an exact-cover choice. The result does not preclude algorithms on sparse graphs of bounded cycle rank, forests, cacti, or other explicit support classes.
