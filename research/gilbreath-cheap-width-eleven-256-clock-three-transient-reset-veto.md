# The cheap width-eleven 256-clock cannot merge through three transient rows

The [width/height trade census](https://github.com/eliottcassidy2000/math/blob/d49b983086030fefa961fb1829c2bcc2baf5525b/research/littlewood-gilbreath-256-clock-width-10-11-height-trade.md) gives one width-eleven 256-orbit at normalized strip cap 42. Its non-merger at minimum physical top cap was proved for cyclic first rows. It in fact cannot merge **at any larger positive top cap** from a cyclic first row, or from any first strip in [0,42]^11 at transient depth at most three into that orbit. This is a finite synthetic strip result; it leaves deeper transient rows open.

Use normalized strip state (0,2,13,2,6,6,11,0,4,0,42). At phase p the wall driver is twice the left strip entry, and the 256-phase clock is fixed. Code an odd-height interval by endpoints [a,b] meaning the consecutive odd heights 2a+1,...,2b+1. A driver d in normalized units sends this interval to another interval with endpoints
```
(a−d if d≤a; d−b−1 if d>b; otherwise 0),
max(|2a+1−2d|, |2b+1−2d|) div 2.
```
The interval includes multiplicity-free possible histories, so shrinking to a singleton is precisely synchronization. On [0,42] the endpoint graph is finite; label an interval as mergeable if its deterministic path hits a singleton before it repeats.

## Exact obstruction

For the 256 cyclic phases the largest number of consecutive odd heights on [1,85] that can merge is distributed as follows:
```
size                     2     3     4     6
number of cyclic phases  6     3   232    15
```
The size-six phases are 59 through 73, indexed from the displayed state with phase 0. On **initial intervals beginning at one**, the strongest mergeable size is only three: 223 phases allow just one, 32 allow two, and only one phase allows three.

For any positive top cap B≥43 in normalized units, start all odds from 1 to 2B−1. The first top driver 2a, 1≤a≤B, leaves an interval beginning at one and containing [1,43]. The smaller interval [1,43] suffices to disprove a merger, regardless of what other wall heights are present. A single transient fold leaves at least eleven of these 22 states because a fold has at most two preimages. This is already more than the maximum of six. With two transit folds at least six remain, so check only phases 59–73. Invert the normalized strip twice there, excluding a cyclic first parent. Among **5,064** two-transient strips in cap 42 not one sends [1,43] to a mergeable interval. For three folds at least three remain. Check all phases with maximal mergeable size ≥3; among **429,269** such three-transient strips none sends [1,43] to a mergeable interval. The calculation relaxes top realizability, so cannot reject a physical tape incorrectly. All propagated test heights remain ≤85 even under a greater physical top cap.

A periodic strip may carry a clock after merging, as in the [minimum positive wall lifts](gilbreath-maximal-strip-clocks-minimal-positive-wall-lifts.md); this cheaper strip cannot be made to do so by changing just the immediate ancestry or raising the top cap. A merger at a deeper transient or a different strip would need a separate test.

## Reproduce the certificate

Use the strip recurrence F and cycle from the first paragraph. Store a three-valued memo on (phase,a,b) by tracing each interval until a singleton or a repetition. For predecessor search, start the new rightmost entry at 42. Moving left, if the new right neighbor is x, the next new entry must be x+v_i or x−v_i, where v_i is the target strip entry, retaining only [0,42] and deduplicating when v_i=0. For each target phase, omit a first predecessor on the cycle, recurse to depth two or three, and record left entries on the path. Apply those entries in reverse order as normalized drivers to [0,21], the index interval for [1,43], then test the resulting interval against the phase memo. The direct finite tests use no transient bound in the future of the cycle and no conjectural upper bound on all transient depths.
