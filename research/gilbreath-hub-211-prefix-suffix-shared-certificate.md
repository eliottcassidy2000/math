# The new 211 guard controls both windows, but by different old tests

The [eight-return window census](https://github.com/eliottcassidy2000/math/blob/62ba775881561d1f4088c7d4a205702049530727/research/gilbreath-hub-eight-reentry-old-guard-window-signatures.md) showed that the new prime 211 forces the seven-return suffix to fail the old 199 test. The same **single** new guard also explains the exclusion of simultaneous old 241 and 263 on the seven-return prefix: a full eight-return word passing 211 cannot pass 241 and 263 on that prefix. This second implication is not a suffix result. Together these give the following per-position cover of failures using only 211: on the prefix, at least one of {241,263} fails; on the suffix, 199 fails.

At depth eight, 211 has the sole starting phase 65. At depth seven, 241 has phases 16 and 198, and 263 has sole phase 32. For the **prefix** the exact conflict table, in coordinates (return, choice block), both one-based, is
```
241 phase   263 phase   empty intersection with 211
    16          32      (4,5)
   198          32      (1,1)
```
The first bad block is already empty between the old phases alone. The second is new: 241 phase 198 wants digit 0 and 211 wants 1 or 2 in that first block. Under suffix alignment, the first conflict shifts to (5,5) and the second disappears; the 198/32 phase pair passes 211 on the full eight-tape. Thus the same new prime has a one-slot suffix certificate for old 199 and a two-slot prefix certificate for the old pair 241/263. Neither certificate asserts that a shorter word actually occurs as primes.

A complete search over the 173 individually permissive eight-guards found that **211 is the only single guard** excluding the old pair on the prefix, and **no single guard** excludes it on the suffix. For every sub-bank of at most three eight-guards not containing 211, the prefix remains compatible with the old pair; on the suffix every eight-sub-bank of at most three guards remains compatible. The full census may still reject the suffix through a larger collection, as the table in the cited note shows.

## Replay

Use the `run`, `intersect`, and word offsets `O` from the [phase-box replay](https://github.com/eliottcassidy2000/math/blob/438af0617338fd58d1c93da163ea340a02c38bb2/research/gilbreath-hub-box-depth456-and-two-slot-obstruction.md). To return the individual bank without counting the full language, replace everything after the `all.sort` in `run` by `return all;`. Then:
```js
const A=run(O,8), G=run(O,7).filter(x=>[241,263].includes(x.p)),F=(1n<<108n)-1n;
for(const i of [0,1]){
 const H=G.map(g=>g.H.map(b=>i?[F,...b]:[...b,F])).reduce(intersect);
 const S=A.map(x=>[x.p,intersect(x.H,H)]);
 const F1=S.filter(([,b])=>!b.length).map(([p])=>p);
 if(F1.join()!==(i?"":"211"))throw Error("single");
 const T=S.filter(([,b])=>b.length);
 for(let j=0;j<T.length;j++)for(let k=j+1;k<T.length;k++){
  const B=intersect(T[j][1],T[k][1]);if(!B.length)throw Error("pair");
  for(let l=k+1;l<T.length;l++)
   if(!B.some(b=>T[l][1].some(c=>b.every((x,n)=>x&c[n]))))throw Error("triple");
 }
}
```
This is the same marked-window comparison as the [one-digit cross-depth obstructions](https://github.com/eliottcassidy2000/math/blob/e5be2394c96aeb6c605ed43efede3dd07c81b4ee/research/gilbreath-hub-two-one-digit-cross-depth-obstructions.md), but one prime carries two different vetoes depending on where the seven-window sits.
