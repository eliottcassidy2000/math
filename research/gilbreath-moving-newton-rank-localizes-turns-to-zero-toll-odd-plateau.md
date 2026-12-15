# The moving Newton rank charges turns only where the marked height is odd

Refine the [moving Newton basis tariff](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-moving-newton-basis-forces-thousands-of-turns.md) using the same [width-8192 actual-prime rank receipt](https://github.com/eliottcassidy2000/math/blob/39649bcfa9288ab9876c6e80122f4b1448aae7b2/research/gilbreath-two-selector-8192-physical-collar-mass.md). The useful new restriction: in the **odd first-failure / three-unit total loss** case, it is not enough to turn thousands of times across the whole route. At least **4,093 direction changes must happen inside one constant odd-height plateau, with at least 4,092 of those turns entirely on internal zero-toll steps**. A deterministic route model that puts turning budget outside that plateau cannot meet the prime rank.

## Exact run price from each orientation

Use the same setup: age e<P, width w=P−e, n remaining steps in a marked triangle, v_j the parity of the marked height, β_j=v_j+v_(j+1) the sibling toll parity, η=v_n. Label steps shifting or nonshifting according to whether the marked column decreases by 1. Within every maximal constant-column run, count **only** the maximal intervals of indices j<n with v_j=1, and sum them to I_0. Write B_1 for the number of shifting steps with β_j=1. The moving Newton coefficient is β_j on a shift and v_j on a nonshift. Each of the I_0 intervals gives at most two binomial pulses by telescoping; each of the B_1 steps gives one, and the endpoint gives at most η. Reflection gives the corresponding I_1 and B_0. Every pulse still has physical width-P rank at most two, since its low coordinate crosses at most one borrow boundary. Thus the certified rank yields the exact-count tariff
```
P−e ≤ 2η + 2 min(B_1+2 I_0, B_0+2 I_1).
```
In particular, **turns on even-height stretches cost no directions here**, however many occur. A suffix of positive certified width with all-even marked heights is impossible: β and η vanish too, so the moving expansion is zero.

## Three units and odd final failure

For an odd first-failure wall height h, the top marked value in the collar is h+1 and η=0. Of the three total units, the last compulsory unit is outside this Newton comparison, leaving two units of earlier integer drop. A single drop of two would keep the whole marked parity even, impossible under the full-rank receipt. Thus the two earlier units occur separately at steps a<b, with odd indices of the marked **height** precisely j=a+1,…,b (these are not required to be odd integers j).

Intersect the step sequence with that single interval. The nonempty intersections of its runs are exactly the intervals counted by I_0 and I_1; if the clipped sequence has t_* turns, I_0+I_1=t_*+1. Both B_0,B_1 are at most two. Taking e=0 and P=8192,
```
8192 ≤ 4 + 4 floor((t_*+1)/2),
t_* ≥ 4093.
```
The marked integer value is unchanged between the two unit drops. For the two step symbols defining any of those counted direction changes, both indices are in a+1,…,b; even when b is the final counted step, the marked cell at b is still on the odd plateau before its drop. Hence all counted turns occur between consecutive marked cells in that constant odd-height block. Internal transitions between cells of the plateau have zero sibling (otherwise the marked height would drop). The edge out of b can have the second unit toll and is not asserted to be zero. If one excludes this exit edge also from the direction count, the lower bound is 4,092 turns on strictly internal zero-toll steps.

Finally, if the last odd toll were followed by a suffix starting at collar age e<P, that suffix would be all even and contradict its certified rank w=P−e. Thus its following age is at least P in the same full-rank regime. These constraints localize the integer geometry that a first failure would require. They do not yet prohibit such a plateau for consecutive prime gaps, and the odd-survivor hypotheses are essential.
