# Gilbreath sparse cones: 53 exceptions suffice for the wall through row 81, not for the reset

The [2,965-exception schedule](https://github.com/eliottcassidy2000/math/blob/d31268b716f4425034ec73119f02be9a13478260/research/gilbreath-sparse-uncolored-cones-after-row-fifteen.md) reproduces the uncolored supports through the full row-81 binary reset. The wall and the global reset depend on different parts of that schedule. The wall through row 81 needs only its **53** exceptions with row t and column i satisfying t+i≤81. In the entire resulting finite wall triangle there are only 2,211 uncolored cells (sum of 82−t for t=16,…,81), not 537,471. Those 53 refer to non-default cone depths; no extra observations are needed. Eight of the 53 have depth sixteen.

For each gate, every earlier cell in its depth-d cone satisfies t'+i'≤t+i. Thus the region t+i≤81 is closed under all dependencies of this observer. Restricting the full replay to that region preserves its supports exactly by induction, including the wall through row 81. The colored-prefix computation can also be restricted after its supports have been prepared as in the original replay. This is not a minimality claim for the 53 exceptions.

Conversely, setting all other cells to default depth two does **not** certify the row-81 binary reset. Exact whole-row replay with just those 53 exceptions still certifies the wall through row 81, but at row 81 it leaves **1,269 nonbinary supports** and largest possible value **21**. The obstruction is therefore off-wall, not a failure of the local wall check. In fact a whole-row replay to row 81 with the pruned schedule performs 100,045 nontrivial cone searches rather than the full schedule's 16,438; weaker supports increase the number of later ambiguous cells. The bookkeeping cost of scheduled depths alone does not control runtime.

To verify the exact comparative counts, filter the published schedule to `([t,i]) => t+i<=81`. In its independent replay, change the line returning at `max<=1` to
~~~js
if(max<=1||t===81)return {t,H,trials,max,
 nonBinary:Q.reduce((n,v)=>n+Number(v.some(x=>x>1)),0)};
~~~
and replace the final baseline assertion with checks at t=81 for trials=100045, max=21 and nonBinary=1269. For the wall-only calculation one may instead stop at t=81 and restrict the loop's row length to 82−t; then no full-grid ambiguities are traversed.

The usual 15 difference-row colors remain supplied. This separates the causal wall certificate from the reset certificate on the measured panel; it does not extend the finite wall beyond row 81 without further work.