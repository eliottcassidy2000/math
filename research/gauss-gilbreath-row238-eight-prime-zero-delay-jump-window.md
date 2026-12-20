# The old eight-prime panel certifies the new rank-ten-million jump at row 238

[Weil's sharp actual depth 238](./weil-gilbreath-sixteen-million-actual-sharp-row238.md) begins in the jump at rank 10,655,461 and is attained at rank 10,655,498. The earlier [optimal eight-prime online panel](./erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md), with no new prime tests, certifies that **every right-ending row-238 cell at appends 10,655,001 through 10,656,250 is binary**. At each append retain every compatible history, including ones that die on a later band. No lookahead, interval sum, exact gap, or endpoint enters the checker. This does not yet certify the rest of the doubled fixture. Row 238 is sharp in the certified window because the actual tape is among the allowed histories and has a 2 in row 237 at rank 10,655,498.

```json
{"panel":[3,5,7,11,13,61,809,5897],"restartRank":10655000,"restartPosition":191904359,"collarStartRank":10654761,"endRank":10656250,"endPositions":[191928199],"depth":238,"maxLiveDiagonals":11,"diagonalRequests":461958,"closures":884,"distinctNontrivialPairs":21103}
```

## Replay

Take the `fixture` and `onlineTail` routines from [Shannon’s exact compiler](./shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md). Compute the forward reachability layers through rank 10,656,250 by the centered offset-mask recurrence from [the four-panel latency note](./littlewood-row174-four-optimal-panel-endpoint-latencies.md). Use the returned `mn,m` arrays to replace the compiler’s repeated forward scans by the following exact singleton helper; an ordinary unmodified scan is also valid. The rank and parent position are inferred from coarse bands, not supplied as a boundary condition.

```js
function singleton(T) {
  while(T>0 && m[T]!==1) --T;
  return [T,mn[T]];
}
const Q=[3,5,7,11,13,61,809,5897];
const R=onlineTail(Q,10656250,10655000,238);
if (R.provisional!==238||R.final!==238||R.peak!==11||
    R.steps!==461958||R.positions.join()!=="191928199")
  throw Error(JSON.stringify(R));
```

Forward reachability uses primes only from the eight named tests, including the standard equality exceptions. The collar preceding the already-arrived singleton retains its exact correlated options. Every descendant history is then checked before it can be pruned by a later append. The initial cutoff is fixed at 238; a nonbinary new cell would force `provisional` to rise. Part of the first-window active state data is relevant to the historic [row-174 split seams](./gauss-row174-four-optimal-panels-two-seams-zero-delay.md), but this is a different tape region and larger certified depth, not an extrapolation.

## Only three prime tests suffice at the jump

The same no-lookahead window 10,655,001–10,656,250 also works using only **{3,5,7}**, or **{3,5,11}**, or **{3,5,13}**. Each smaller panel determined its restart from the entire preceding band prefix using only its own tests. None borrowed the eight-prime endpoint or exact magnitudes. All three restart at rank 10,655,000 and recover the exact correlated collar back to rank 10,654,761. The 7- and 11-panels force endpoint 191,928,199; the 13-panel still allows 191,928,211 as a second endpoint without allowing a nonbinary last cell.

| Panel | Peak live diagonals | Difference requests | Final endpoints |
|---|---:|---:|---|
| 3,5,7 | 29 | 599,522 | 191,928,199 |
| 3,5,11 | 29 | 719,474 | 191,928,199 |
| 3,5,13 | 33 | 849,660 | 191,928,199; 191,928,211 |

All five four-element subsets of {3,5,7,11,13} also pass the same window. In particular, the one omitting 3 has a wider history search (peak 3,558) but still passes. Replay by changing only Q in the earlier invocation, asserting `R.provisional===238` and comparing the displayed quantities. These are bounded regional results about row 238, not a claim of an eight-to-three reduction across the entire tape, or exact earlier heights.
