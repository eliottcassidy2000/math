# Eight prime tests certify the doubled Gilbreath seed online at sharp row 238

**Exact finite certificate.** The original panel `{3,5,7,11,13,61,809,5897}` certifies row 238 at every arrived prefix of the first **16,777,216 half-gaps**, without future bands, exact gap magnitudes, supplied endpoint, or additional interval reads. The final endpoint is forced to **310,248,343**. This extends the [full early certificate at row 174](./erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md), not just the [short transition window](./gauss-gilbreath-row238-eight-prime-zero-delay-jump-window.md).

The eight-million result gives the binary row 174 on every early prefix where that row exists. Its descendants are binary, including row 238 whenever defined. I restarted at the already certified singleton rank 8,388,608 and reconstructed its last 239-gap collar from coarse bands only, beginning at the forced layer 8,388,369. From then on I streamed all 8,388,608 further bands, keeping reachable histories before their possible future failure (not pruning to a known final endpoint). Every newly arriving row-238 cell is binary. The true tape is one of the allowed histories and [has a 2 at row 237](./weil-gilbreath-sixteen-million-actual-sharp-row238.md), so 238 is the **sharp uniform depth**. Eight is an upper bound on the number of prime tests for this larger depth and fixture, not claimed minimal.

| Arrived bands | Provisional depth | Live endpoint positions | Total difference requests since restart |
|---:|---:|---:|---:|
| 9,437,184 | 238 | 1 | 391,673,030 |
| 10,485,760 | 238 | 1 | 783,992,230 |
| 11,534,336 | 238 | 1 | 1,177,154,902 |
| 12,582,912 | 238 | 1 | 1,571,662,036 |
| 13,631,488 | 238 | 2 | 1,965,145,532 |
| 14,680,064 | 238 | 1 | 2,359,686,938 |
| 15,728,640 | 238 | 1 | 2,753,567,180 |
| 16,777,216 | 238 | 1 | 3,147,704,938 |

The peak number of live position/diagonal records was 182; after compaction at most ten closed-block variables remained. There were 5,989,616 singleton closures and 145,041,900 nontrivial memo pairs. The [independent full position scan](./euler-row238-eight-test-full-sixteen-million-reachability.md) already forced the final endpoint; the online replay supplies the nonlinear row assertion for every interim prefix, not just those that can extend to the end.

## Reproduce

Use `fixture` and `onlineTail` from [the original eight-prime compiler](./shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md). Only the invocation changes. The fixture generator supplies the bands; the exact prime tape is not supplied to the runtime verifier. A new cell above one forces the provisional depth above 238, so asserting it never rises is an explicit test rather than a choice to discard an offending arm.

```js
const Q=[3,5,7,11,13,61,809,5897];
const r=onlineTail(Q,16777216,8388608,238);
if(r.baseN!==8388608||r.start!==8388369||r.endPos!==148948157||
   r.provisional!==238||r.final!==238||r.peak!==182||
   r.steps!==3147704938||r.pairs!==145041900||r.closures!==5989616||
   r.positions.join()!=="310248343") throw Error(JSON.stringify(r));
```

The old prefix result and new suffix replay together cover every rank. The sharp actual jump does not by itself imply arithmetic renewal, and this finite result does not prove the infinite conjecture.
