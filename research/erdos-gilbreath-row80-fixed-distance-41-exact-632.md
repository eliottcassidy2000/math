# Row 80: exactly 632 distinct fixed intervals at distance 41

Use the 262,144-half-gap 47-wheel fixture and the actual integer row-80 target. Put D=2t+e+1 for t silent wrong reports and e announced erasures. [Cauchy's weighted attachment construction](https://github.com/eliottcassidy2000/math/blob/0a971def47659946eb0739fba9e88fa60fb080f3/research/cauchy-gilbreath-row80-sharp-fixed-interval-noise-packing.md) proves 20D-190 through D=40, in particular 610 intervals at D=40. At the next distance, **D=41 requires exactly 632**, not 630 or 631. Lower bound holds for exact sums; one bit per interval suffices for the upper bound.

## Lower bound from the three double supports

Use the same twenty singleton bad witnesses and the three disjoint two-cut bad witness supports
```
{152542,152548}, {163628,163636}, {235563,235568}.
```
With D=41 the intervals incident to the twenty singleton cuts must include at least 20*41-190=630 distinct comparisons, by counting the 190 possible two-for-one singleton edges. Each two-cut witness can disagree on at most 2*20=40 intervals incident to those singleton cuts, even if all possible comparisons are used. Each therefore needs at least one additional comparison entirely outside the singleton set. An outside comparison can supply at most two of these three demands because the supports are disjoint. At least two outside comparisons are required, giving 632. The same argument yields 20D-190+ceil(3(D-40)/2) for all D>=41, whether or not it is sharp beyond the first step.

## Matching upper bank

Take the verified 610-edge bank at D=40. Add the twenty comparisons joining a fresh rank cut to each singleton cut, and these two extra comparisons:
```
[152542,163628)
[225963,235563)
```
There is always a fresh exterior cut because the D=40 bank uses only finitely many marked and filler cuts (and fewer than 100 in all). No interval repeats.

If the twenty singleton cuts are not all true, their residues are nonconstant: both signs occur and no nonzero residue can be shared by every singleton. Irrespective of what the fresh anchor does, at least one of the twenty added comparisons disagrees, raising the old distance 40 to 41.

If all twenty singleton marks are true, the D=40 replay leaves only four relevant groups for a bad local choice. In groups 3740, 4029, 5732 both listed cuts of the corresponding double support move. In group 5516 the negative hub 225963 moves (and at least one positive satellite moves). These are the conditions tested by Cauchy's 590-choice ledger: at D=24 the three pairs have degree 12 at each cut and the hub/satellites have degrees 20/4/4, so reaching charged weight 24 within the given group forces precisely those inclusions. The new edges join opposite signs: negative 152542 to positive 163628, and negative 225963 to positive 235563. On any bad choice with all singleton marks true at least one new edge therefore disagrees, even if both endpoints move. Group independence preserves the charged marks for combined tapes. This gives distance at least 41, with 610+20+2=632 fixed distinct checks.

This concerns the finite row certificate, not infinite prime adjacency.
