# All four eight-prime panels clear both seam windows at zero delay

[Euler's clause reduction](./euler-row174-eight-prime-ceiling-four-possible-panels.md) leaves the common bank {3,5,11,61,809,5897} plus one of {13,17} and one of {7,2003}. [Erdős's full zero-delay certificate](./erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md) settles (13,7) through the eight-million final tape. [Cauchy's jump-window replay](./cauchy-gilbreath-row174-four-panels-online-jump-window.md) covers the jump on each alternative. I checked all four panels at **both row-174 hot seams** and at two long-latency endpoint windows, retaining every candidate history at every append. This checks regions on the replacement panels, not their full tape.

All four passes for each of these rank ranges (last arrived singleton to displayed right rank, returning no depth increase above 174):
- 5,415,400 to 5,419,000, the first seam.
- 6,955,500 to 6,959,900, the second seam.
- 5,746,890 to 5,747,040, containing the first 21-band latency extremum of (13,7).
- 8,353,000 to 8,353,300, containing its second extremum.

| Added pair | First seam peak live diagonals | Second seam peak live diagonals | First latency window | Second latency window |
|---|---:|---:|---:|---:|
| 13,7 | 11 | 14 | 8 | 9 |
| 17,7 | 12 | 21 | 8 | 9 |
| 13,2003 | 34 | 48 | 16 | 12 |
| 17,2003 | 34 | 48 | 16 | 12 |

The replacement 2003 admits substantially more correlated histories at the second seam, yet no bad row-174 cell. The number of diagonal requests at that seam is 1,216,260, 1,258,020, 1,591,230, 1,747,134 respectively. This is a never-look-ahead row check, not the related [endpoint clearance delay](./littlewood-row174-four-optimal-panel-endpoint-latencies.md).

## Reproduction

Use the `fixture` and `onlineTail` source in [Shannon's full-prefix note](./shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md). Generate the eight-million coarse bands once. For each Q, use the forward mask code in Littlewood's delay note to fill `mn,m` with every reachable position using only arrived bands; never condition the masks on a later endpoint. Replace `fixture(N)` inside `onlineTail` by the shared fixture, and replace its `singleton(T)` helper by
```js
function singleton(T) {
  while (T>0 && m[T]!==1) T--;
  return [T,mn[T]];
}
```
For each displayed rank pair [a,b], call `onlineTail(Q,b,a,174)` and assert both `final===174` and `provisional===174`. The initializer constructs the full preceding collar conditioned only on the already-arrived singleton, so the ranges require no online oracle for unknown future positions. The windows are late enough for the 175-gap collar. None of these finite checks implies the Gilbreath conjecture.
