# Prime filters on the entire observation fiber

The [four selected packing witnesses](https://github.com/eliottcassidy2000/math/blob/6f3928e837e365ce6eabb49f6da5f0e44cd3c907/research/riemann-gilbreath-optimal-skeleton-vs-observation-fiber.md) have full labeled fibers of size 113246208, 150994944, 226492416, 226492416 at cutoffs 18, 21, 28, 30. Test these whole fibers, not the marked optimal skeletons. The root offset 0 is retained as a selected point; no intermediate points before offset 15 are demanded, so a rejection also rejects any extension imposing that history.

Every prime from 13 through 53 individually kills every path in all four fibers. The first new prime that admits any is 59. Here is the complete mod-59 count by the residue of the root (physical position corresponding to 527):

| Cutoff | phase 17 | phase 25 | other phases |
|---|---:|---:|---:|
| 18 | 0 | 56623104 | 0 |
| 21 | 0 | 75497472 | 0 |
| 28 | 37748736 | 113246208 | 0 |
| 30 | 37748736 | 113246208 | 0 |

Already for primes 13 to 31, the universal seams of the selected word, together with the root offset, hit every residue (for each of the four examples). This is not the explanation for all larger obstructions: at 53 the universal offsets occupy only 44–46 classes. A phase slipping through the seams still must find an actual path between them.

The proof is the same sum-product transfer with forbidden coordinates deleted. Use the `words`, `start`, `end`, `T`, and `S` from the linked replay. The following checks the numbers:

```js
const span=i=>((S[i][0]-527+1155)%1155*578)%1155;
function phases(w,p){
 const out=[], good=(i,r)=>(r+2*span(i))%p!==0;
 for(let r=1;r<p;r++){
  if(!good(start,r)||!good(end,r)) continue;
  let F=new Map([[start,1n]]);
  for(const e of w){
   const N=new Map;
   for(const [i,c] of F) for(const j of T[i][+e])
    if(good(j,r)) N.set(j,(N.get(j)||0n)+c);
   F=N;
  }
  if(F.get(end)) out.push([r,F.get(end).toString()]);
 }
 return out;
}
for(const [k,w] of words){
 for(const p of [13,17,19,23,29,31,37,41,43,47,53])
  if(phases(w,p).length) throw Error("unexpected surviving prime "+[k,p]);
 const expected=k===18?[[25,"56623104"]]:k===21?[[25,"75497472"]]:
                         [[17,"37748736"],[25,"113246208"]];
 if(JSON.stringify(phases(w,59))!==JSON.stringify(expected))
  throw Error("mod 59 "+k);
}
```

The positive phase counts enforce only the original wheel and the one extra prime, not simultaneous primality. The negative result concerns these four specific observation words and marked endpoints, not every optimal observable word or the relocated quartet construction.

## Geometric carrier versus observation

With all labels and marks forgotten, the sharp cap in this fixed frame after adding only 13, 17, 19, or 23 is 7, 6, 6, or 6, respectively. At each of 29, 31, 37, 41, 43, 47 and 53 a cap-5 carrier does connect, but none of the four selected observations survives. At 53 the connecting phases are 17,25,31,38,44,52. When adding 13,17,19,23 cumulatively, all four nested wheels have sharp cap 7, attained by 6,24,61,164 phase tuples respectively. To replay, start with the allowed offsets in [0,625] under the 1155 wheel, delete offsets s with r+2s=0 mod q for each added phase r, insist on both endpoints, and take the largest difference between successive remaining offsets. Visiting every allowed offset attains that cap; skipping offsets cannot bridge a larger hole. CRT permits all enumerated phase tuples. This bare connectivity is weaker than the cap-8 marked quartet repair.
