# The optimal seven-test panel keeps row 161 online through 4,194,304 half-gaps

Use the standard bands and parities, initial prime 3, and **{3,5,7,11,13,61,151}**. Continue the [first-gap-to-two-million online proof](https://github.com/eliottcassidy2000/math/blob/a08f3af4afe7b9962241ff81e99804d6a96c2838/research/shannon-gilbreath-optimal-seven-test-online-first-gap-to-two-million.md) through 4,194,304 gaps. **Every prefix remains certified by depth 161**, with no future bands, exact gap magnitudes, or endpoint supplied. The same depth is [sharp on the actual tape](https://github.com/eliottcassidy2000/math/blob/f633eeda741f85f4e7e1b52f2dd4b88dc93372c0/research/nemenyi-gilbreath-four-million-actual-sharp-row161.md).

The restart cut at 2,093,056 has forced position 34,064,539. At the old target 2,097,152 the position is 34,136,077. Across the extension the peak open-path register is 61; there are 522,183,375 difference requests (28,514,765 nonterminal applications) and 118 compactions. At the new target, three open diagram states retain **two different terminal positions**, 71,378,617 and 71,378,621. The first is composite (181·394357) and passes all seven divisibility tests. Nevertheless the two positions induce the same binary row, since the binary row is fixed by its parities. This certificate does not recover the endpoint and does not require doing so.

Eight extension checkpoints, each with all prior prefixes certified at depth 161:
```
2359296 161 2 39
2621440 161 1 61
2883584 161 3 61
3145728 161 4 61
3407872 161 1 61
3670016 161 3 61
3932160 161 3 61
4194304 161 3 61
```
Columns: prefix size, universal depth, current diagram state count, and extension peak.

## Why a short restart is sufficient

The binary depth-161 certificate for the first 2,097,152 gaps is already available online. To continue it, no old absolute-difference values outside the current right diagonal through depth 161 are needed. Its raw support is exactly the last 162 half-gaps. Every later needed value beyond depth 161 comes from the binary parity rule. Before that raw support, take a singleton position layer found by forward wheel reachability alone, then reconstruct only the last diagonal from that forced start. The node diagram on the suffix is exact: all permitted suffixes splice to a prior wheel path at the same singleton, and all compatible complete prefixes restrict to one of the suffixes it includes. If necessary, prune only to the already supplied two-million prefix; that is not future-band pruning at any extension prefix. The earlier leading wall is inherited from the previous certified stream, not assumed for unconstrained suffixes.

This restart changes storage, not the observation model. For the suffix run the initial coordinate is proved unique using only the bands, the known start 3, and the same seven tests. The fixed array bound in the sieve was an implementation convenience; no later prime position is fed into the inference.

## Sharpness transfers to longer fixed prefixes

The seven disjoint rejection witnesses at two million in the [lower-bound table](https://github.com/eliottcassidy2000/math/blob/762d07692d927e1f94edba36970557ce82f6e67e/research/hadamard-gilbreath-two-million-row161-optimal-replacement-panels.md) are all equal-span edits. Extend each by the unmodified actual tail. Their altered row-161 cells cannot change after appending more gaps, and no extra rejection factor appears because every candidate in the tail is an actual prime. Thus at every longer prefix, even for a final-prefix-only certificate, seven tests and maximum test at least 151 remain necessary for depth 161. At the joint optimum the same four candidate panels are the only possibilities; any claim that all four remain sufficient requires separate upper replays.

## Reproduce the restart

Use `fixture` and `onlineStream` from the pinned [open-path proof](https://github.com/eliottcassidy2000/math/blob/a7dbf8f567c118b9b16f8c6bcfb00e721f47ee5f/research/shannon-gilbreath-online-wheel-stream-open-path-register-million-prefix.md). Compute the initial cut by forwarding position sets alone:
```js
const Q=[3,5,7,11,13,61,151], N=4194304, root=2097152;
const F=fixture(N), pass=n=>Q.every(q=>n===q||n%q!==0);
let X=[3],offset=0,start=3;
for(let j=0;j<root;j++){
 let Y=[];
 for(const p of X){
  let u=p+2*F.lo[j], v=p+2*F.hi[j];
  if(u!==Y.at(-1)&&pass(u))Y.push(u);
  if(v!==u&&v!==Y.at(-1)&&pass(v))Y.push(v);
 }
 X=Y;
 if(X.length===1&&j+1<=root-4096){offset=j+1;start=X[0];}
}
if(offset!==2093056||start!==34064539||X.join()!=="34136077")throw Error("restart");
const SOURCE={lo:F.lo.slice(offset),hi:F.hi.slice(offset),start};
```
In `onlineStream`, take lo, hi and start from SOURCE instead of its own fixture. Initialize base and pos[0] to start instead of 3. Replace each divisibility table access M[x] by pass(x) and omit the returned diagnostic prime field. Invoke `onlineStream(Q,N-offset,root-offset,161)`. Check final and provisional depth 161, final positions [71378617,71378621], and peak 61. The expected prime used by the separate actual-tape audit is not a checker input.

Thus seven and 151 remain the two sharp panel minima at four million for depth 161. This is a finite certificate only, not indefinite renewal.
