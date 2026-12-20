# The grouped seed is in fact identical, not merely cap-and-parity safe

Re-running the [four-site group certificate](https://github.com/eliottcassidy2000/math/blob/cdb5b2bc1ada2511cbdb4443f388f564d740787a/research/shannon-gilbreath-row110-four-site-grouped-coarse-bank-83282.md) with the stricter requirement that every isolated alternative has **no changed site at depth 110** gives exactly the same bank, group by group, as the cap-and-lane check (both palette choices). Thus the 77,105 standard-band and **83,282 shifted-band** unread magnitudes certify the *identical entire* row110, not just its cap and binary lane. All earlier wall tests pass for every completion. The common exact seed is binary after two more rows (row112), as checked by the existing [Littlewood seed replay](https://github.com/eliottcassidy2000/math/blob/c1ccabae0b08ee97ed22417f5ef8bc08f7fe449a/research/littlewood-gilbreath-row110-coarse-seed-by-disjoint-dying-patches.md).

The same stronger check on the [pair-sum bank](https://github.com/eliottcassidy2000/math/blob/af87fc1e6f5ec10b9ea7b3ff0e0796e327afd10e/research/shannon-gilbreath-row110-adaptive-pair-sum-support-packing.md) in reverse order gives **49,180** erased raw values again (24,590 pairs), with more than 2^53820 compatible completions. This is a different read model than the individual two-value bands. The exact-row version uses one pair sum plus parities, and no exact individual magnitudes in selected pairs.

In the code of either linked parent proof replace the test
```js
if(i===0&&x[i-L]>1||t===d&&x[i-L]>(i%2===lane?1:2))return null;
```
with
```js
if(i===0&&x[i-L]>1||t===d)return null;
```
inside the loop over changed cells. Now any patch still alive at row110 is rejected. The canonical representative verification is repeated without supplying the erased choices. All other logic is unchanged.

Exact output:
```
old group4: 77105, same mask as cap test, last extinction110
new group4: 83282, same mask as cap test, last extinction110
pair-sum reverse: 49180, log2 completions 53820.5065107066, last extinction110
```
The masks for both individual-band models were compared directly as arrays of groups, not just by cardinality.

These finite certificates are stronger than the previous cap claims, but still require the retained exact raw measurements and offline-selected mask.