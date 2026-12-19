# Rule 30: the surviving 3/16 gap cycle fails by width 28

The [3/16 gap-count witness through width 27](https://github.com/eliottcassidy2000/math/blob/011c32488d2ee1e9cc14f3f71e59e26b182dd4f4/research/hadamard-rule30-width27-exact-gap-share-and-width26-time-bound.md) repeats `4113411342441413`. The following 22-gap factor is forbidden in width **28**, even from unrestricted starting states:

    4113411342441413411341
It forces 78 zero-phase samples including the last mark. There is no periodicity assumption on the width-28 exterior.

The same scan for the [5/22 elapsed-share equality word](https://github.com/eliottcassidy2000/math/blob/011c32488d2ee1e9cc14f3f71e59e26b182dd4f4/research/hadamard-rule30-width27-exact-gap-share-and-width26-time-bound.md#further-elapsed-cut-522) supplies a separate width **26** forbidden factor from unrestricted starts:

    41134111341411134111111341111341134111341
It forces 124 samples including the last mark. This extends the previous no-lift claim, which began in a stable width-25 bank, to a certificate usable directly in a finite language product.

## Whole-bank prefix widening

Use [the projected-prefix replay](https://github.com/eliottcassidy2000/math/blob/bc79377d5a96efded25add9a9d30fd813d352d3c/research/hadamard-rule30-width26-unrestricted-79-sample-cut.md), starting at **width 23** instead of 24. Enforce 24 samples with both free exterior choices at each elementary tick. Lift all retained words by every assignment of the omitted outer bits, and continue at the target width. Projection makes this a superset of all target-width possibilities, so an empty bank is an exact obstruction. Positive counts before emptiness are for the superset and are not a sharp target-width feasibility claim.

At width 28 the lifted bank has 76,704 states, and its final eight sizes are (2696,2953,3373,3844,4387,5060,5847,0). At width 26 the second lifted bank has 19,176 states, and its final eight sizes are (888,973,1050,1150,1275,1446,1694,0).

Use the linked replay with `W=23` in fullScan and `w-23`, `2**23` in the hybrid assignments. The following exact checks suffice:
~~~js
const a=hybrid(28,"4113411342441413",0,24,78);
if(a.n!==78||a.C[0]!==76704||a.C.slice(-8).join()!=="2696,2953,3373,3844,4387,5060,5847,0")
 throw Error("width-28 cut");
const b=hybrid(26,"411341113414111341111113411113",0,24,124);
if(b.n!==124||b.C[0]!==19176||b.C.slice(-8).join()!=="888,973,1050,1150,1275,1446,1694,0")
 throw Error("width-26 cut");
~~~

An independent cross-check on the earlier [3/13 candidate](https://github.com/eliottcassidy2000/math/blob/a0168719ae51b4565ee5ecf3dafca49649f66d07/research/euler-rule30-width26-47-sample-cut-and-three-over-thirteen.md) finds failure at width 24 on sample 96. Trimming six leading gaps recovers exactly [Paley's known 79-sample factor](https://github.com/eliottcassidy2000/math/blob/e510a846c3a31c421924320485495d7bde5d8e83/research/rule30-width26-equality-walk-79-sample-width24-cut.md), not another independent constraint. The width-28 cut excludes repetition of the displayed pure witness, not all ways of mixing the two width-25 critical cycles. Neither new cut here has been used to certify a new rate or to rule out alternation at the fixed singleton center.
