# Exact depth–latency tradeoff of the two online row-174 bits

Use the seven original tests and the [two interval-bit online certificate](https://github.com/eliottcassidy2000/math/blob/ffc491b4196fcd44b8b59ea109d3217eee9e98d1/research/euler-eight-million-online-row174-seven-tests-two-arriving-bits.md). Raising the allowed reset depth by **one**, from 174 to 175, increases the second seam's usable query slots from **9 to 22**. Raising it to **176** removes the need for the second bit entirely. The first bit remains necessary through depth 190; it has exceptional long slack, so it is not the bottleneck. At depth 191 no bits are needed.

| Allowed depth | First seam first bad prefix | Second seam first bad prefix | Minimum bits, noiseless | Maximum 2t+e at one query per append |
|---|---:|---:|---:|---:|
| 174 | 5418153 | 6957875 | 2 | 8 |
| 175 | 5418153 | 6957888 | 2 | 21 |
| 176–185 | 5418153 | none | 1 | 165 |
| 186 | 5418161 | none | 1 | 173 |
| 187–190 | 5418163 | none | 1 | 175 |
| 191 | none | none | 0 | no interval-query constraint |

Here “minimum bits” and the per-append bounds concern the causal online stream using the original seven tests, no exact gaps or given endpoints. One offline exact sum cannot in general replace the two bits either, by the joint same-sign swap. For the online lower bound, the first deadline precedes the second controlling cut; an interval read that is made before the second cut arrives gives no information about its pure swap.

## Why a finite open-window replay suffices

The [depth-174 latency proof](https://github.com/eliottcassidy2000/math/blob/50ce6efe920443762472e0c95301264837d9122b/research/gilbreath-eight-million-latest-bit-purchase-online-slack.md) gives the two singleton-delimited ambiguity blocks [5417987,5417989) and [6957865,6957868). Each pin changes path choices exclusively inside its block; outside both, the known pinned online certificate settles all depths ≥174. A depth-d cell depends on d+1 consecutive raw gaps, so no new rightmost nonbinary cell due to the pin is possible after the block's right cut plus d. Thus checking each relevant open prefix through B+230 (farther than either bound when d≤191) suffices. A depth row which is binary stays binary under adjacent absolute differences. Older cells are also included in the open-window fold; their values do not change on appending bands. The unaugmented depth-191 result follows both from the local observation and the [independent global seven-test replay](https://github.com/eliottcassidy2000/math/blob/33cb8c682f665215147d90781821f644b8398415/research/shannon-gilbreath-eight-million-seven-test-online191-exact-jump-ledger.md).

For the 175 second-seam lower bound, the bad cell is 6957712 of height 2; taking the difference of row-174 values at 6957712 and 6957713 on the pure swapped tape gives that value. The second swap's difference persists at row 175, although its earliest bad cell is not the depth-174 first-hit cell shifted by one. For the higher first-seam deadlines, the first window's four row-174 live cells depend only on the swap; every higher nonbinary descendant is therefore on the pure swap world. These give not only upper bounds from all paths but indistinguishable pure bad tapes until their controlling cuts arrive.

A cut B has deadline T, hence exactly T−B+1 possible informative query slots when querying once per append. The true tape and its pure swap agree on every earlier interval, even full exact sums. Erasing e and splitting 2t disagreeing reports is the matching lower bound. The upper uses distinct earlier neutral anchors, one comparison per append; the seam slots do not overlap. Hundreds of such anchors are already available before the first seam. The minimum of the active slot capacities gives the displayed envelope.

## Replay patch

Use the graph and evalDepth routines in the latency proof with sieve 124000000, then replace the final loop with the following. The early starts are verified forced layers; every query uses only the bands of the prefix being evaluated.
```js
const out=[];
for(const [aa,B] of [[5415500,5417988],[6956000,6957867]]){
 const p=graph(aa,B+245);
 let j=B-200-aa;while(p.L[j].length!==1)j--;
 const a=aa+j,A=p.L.slice(j),raw=p.raw.slice(j),gaps=p.gaps.slice(j);
 let vals=[];
 for(let d=174;d<=191;d++){
   let first=null;
   for(let n=B-a;n<=B-a+230;n++){
     const h=evalDepth(A.slice(0,n+1),raw.slice(0,n),gaps.slice(0,n),d);
     if(h.length){first=[a+n,h[0][0]+a,h[0][1]];break;}
   }
   vals.push([d,first]);
 }
 out.push({a,B,vals});
}
return out;
```
Expected starts: 5417788 and 6957667. These are finite deadline and fault results, not an all-scale prime estimate.
