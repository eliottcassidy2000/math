# Smaller height quotas go first in the optimistic Pascal ledger, but not in the real one

This simplifies the unequal-quota search left by the [all-period covering-radius ceilings](./hardy-gilbreath-pascal-all-periods-height-pipeline-ceilings.md) for the [2,450-gap integer certificate](./littlewood-gilbreath-2450-terminal-gaps-32-layers.md).

Write g(j,q) for the minimum window length whose j-column Pascal covering radius can pay q parity charges. It is nondecreasing both in q and in j: increasing j enlarges the nested error-correction subspace, which can only decrease its covering radius at a fixed length. The optimistic ledger charges g(j,q) at every cell, regardless of start time or actual source bits. **For any multiset of layer quotas, sorting them increasingly minimizes every finishing time in the optimistic ledger.** There is no independence assumption beyond the optimistic model.

## The two-row exchange

Fix any entry column i and exit column j≥i across two adjacent rows. Write A_x=g(x,a) and B_x=g(x,b) for a≤b. A path can change rows at exactly one column k; the cell at k is in both rows. In small-then-large order its weight is
```
sum_{x=i}^j B_x + A_k − sum_{x=i}^{k−1}(B_x−A_x)
    ≤ sum_{x=i}^j B_x + A_j.
```
The inequality uses A_k≤A_j and B_x≥A_x. In large-then-small order the path changing rows at j attains the right-hand side. Thus for every pair of entry and exit columns, the two-row maximum path weight is no larger in the increasing order. Replacing an inversion cannot increase any whole-grid maximum because the rest of a path is unchanged. The common initial time 16 makes no difference. Repeating exchanges proves the claim simultaneously for all terminal columns. This is a max-plus statement, not an assertion that any one baseline attains all the optimal cell weights.

For example, using one quota 63 and 127 quotas 64, putting 63 at the front raises the width *not excluded by this optimistic test* to **2,846**, reaching its deadline at row 4,691,789. Putting that same quota last gives 2,845, as in Hardy's equal-drop convention. The distinction is only about these hypothetical stopwatches; neither number is a certified terminal width.

## Small exact hostile test for the actual parity tape

Use two columns (allowed predecessor indices 0 and 1) and launch at time 0 with left source bits
```
E = 1,1,0,1,0,0,1,0,1
```
on ticks 0,…,8. The first column pays observed source 1s directly. For the second column a local report toggles after each source 1 and starts with either bit; the guaranteed odd charge is the smaller of its two baseline symbol counts. Apply the same readiness rule as in the real height ledger. The finishing times are
```
quotas 1 then 2:  (1,3) then (4,9)
quotas 2 then 1:  (2,6) then (4,8)
```
So the increasing order is strictly worse on this actual synthetic bit tape even though it is always best in the pointwise optimistic ledger. The finite source can be shifted after any fixed launch time by padding; no consecutive-prime realization is asserted. A useful next comparison is testing highly nonuniform multisets in both directions on the fixed prime-derived source, rather than taking its sorted optimistic certificate as an actual schedule.

The exchange also applies to generic grids with a nonnegative stopwatch that is nondecreasing in the row quota and the column index. It is the loss of dependence on the *starting tick* that permits sorting; the counterexample shows why reintroducing the actual source is not harmless.

## A reproducible uneven candidate

A two-block search suggested the multiset **71 quotas of 52, 13 of 95, and 34 of 96** (118 layers, total exactly 8,191). In sorted order it leaves **2,866** columns unexcluded: the optimistic final time at 2,866 is 4,692,364, and at 2,867 is 4,695,404. This is 20 columns beyond the nearly uniform 128-layer example above. These are exact arithmetic values *for this plan*, not a global optimum or an attainment by the prime-derived tape. To reproduce, run the `ceil` function in the [all-period replay](./hardy-gilbreath-pascal-all-periods-height-pipeline-ceilings.md):
```js
ceil([...Array(71).fill(52), ...Array(13).fill(95), ...Array(34).fill(96)])
// [2866, 4692364, 4695404]
```
