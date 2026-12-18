# Three row-one flips still cannot pass depth 72

The sharp [two-flip cutoff](./gilbreath-two-lower-flips-sharp-infinite-cutoff-depth-72.md) persists after buying a third flip at row one. This holds for all-prime-admissible tapes and for actual increasing prime tapes, including the exceptional small-prime labels. The earlier two-flip witness attains admissibility at 72; no genuine prime tape is asserted there.

Use the same fully marked recurrence and allow b<3 instead of b<2. Every surviving state retains its actual flip history in the finite positive replay. The modular overapproximation allows arbitrary top signs, omits positivity, and even permits the three flips at nonphysical end positions. Across the 120 starting phases it now dies by **113** moves, instead of 111. Phase 67 is again the only last phase and the peak population is 15,274. Thus any actual prime tape, with the same at-most-three left exceptions (that argument used only odd half-gaps and the depth-two driver bound, not the flip count), must have d≤116. Among depths above 72, exactly the following pass the relaxed right-end check even with the three exceptions:

    73 74 75 76 77 81 82 83 88 89 95.

The positive finite exception audit eliminates all of them:

| depth | marked paths after allowing the last 3 labels off-wheel | surviving translations |
|---:|---:|---:|
|73|2352|0|
|74|1920|0|
|75|1512|0|
|76|1120|0|
|77|1480|0|
|81|855|0|
|82|783|0|
|83|920|0|
|88|102|0|
|89|102|0|
|95|440|0|

This counts 11,586 marked wheel phases, not distinct tapes. For each word there is a covering prime ℓ, so any prime translation must start at a prime ≤ℓ. Allow the possibility that an individual label equals its sieving prime. This is the exact [small-exception certificate](./gilbreath-two-lower-flips-small-prime-exceptions-cutoff-72.md), with budget 3, not an assumption of admissibility for all actual prime tapes.

For replay, take chase from the periodic note and exc, vals, ob, poss from the small-exception note. Replace only b<2 by b<3 in chase. With the unchanged exact inverse and the enlarged budget:

```js
const A=Array.from({length:120},(_,d)=>chase(d,113));
if(A.some(r=>r.tail.at(-1)!==0))throw Error("live phase");
if(A.flatMap((r,i)=>r.stop===113?[i]:[]).join()!=="67")throw Error("last phase");
if(Math.max(...A.map(r=>r.max))!==15274)throw Error("peak");
const live=[];
for(let d=73;d<=116;d++)if(A[d%120].stop>d-4)live.push(d);
if(live.join()!=="73,74,75,76,77,81,82,83,88,89,95")throw Error("live list");
const counts=[];
for(let d of live){
 const a=exc(d,3);
 if(poss(d,a).length)throw Error("prime/ admissible translation "+d);
 counts.push(a.length);
}
if(counts.join()!=="2352,1920,1512,1120,1480,855,783,920,102,102,440")throw Error("count");
```

The extra register can lengthen the modular time-to-failure and multiply the number of transient words without extending the set of exposed depths past 72. No claim is made for four flips or for different rows.
