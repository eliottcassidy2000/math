# With half-gaps at most five, length six is sharp through ten billion

For actual consecutive odd primes with all participating half-gaps at most five, the third absolute-difference row of the half-gaps has sharp positive-multiple-of-three run length **six** for starts at most 10^10. Allowing half-gaps up to six [does not increase the maximum](https://github.com/eliottcassidy2000/math/blob/dd9d502d0ea022f1ec962c86820a17ef7df53bcb/research/weil-gilbreath-cap-six-through-nine-sharp-profile-ten-billion.md), but increases the exact attainment count from two to ten.

The only two starts at cap five are 5658477233 (half-gap word 345154515) and 4034348767 (515451545). Both produce a third row of six threes. Dually, the wheel permits forty length-six marks, so this is not simply a formal impossibility of the cap.

## Replay

Use the three definitions catalog, scan, classify from the [sharp cap-nine replay](https://github.com/eliottcassidy2000/math/blob/7547d5db2c911283f3a6663ca506ed9b366807be/research/weil-gilbreath-cap-nine-sharp-nine-through-ten-billion.md), omitting its driver. Change the group overlap threshold in scan from 12 to 9. Then run:
```js
let C=[0,1,2].map(r=>catalog(6,r).filter(([w])=>!/[6789]/.test(w)));
if(JSON.stringify(C.map(a=>a.length))!=="[40,0,0]")throw Error("lanes");
const G=scan(C.flat(),10008n,10000000000n,3000,()=>{});
if(G.length!==16||G.reduce((a,b)=>a+b.classes,0)!==1986992||
 G.reduce((a,b)=>a+b.afterTwo,0)!==2320180)throw Error("sieve");
const R=classify(G);
if(R.composites.length!==1026||R.allPrime.length!==18||
 JSON.stringify(R.allPrime.filter(a=>!a[3].length))!==
 JSON.stringify([["5658477233","345154515",859,[]],["4034348767","515451545",956,[]]]))throw Error("adjacency");
```
All forty marks survive admissibility for primes through 23, verified by tallying distinct partial sums modulo each prime (each mark has only ten selected sites, so at primes above eleven this screen is automatic). Sixteen of the eighteen remaining all-selected-prime marks miss intervening primes. Starts below 10008 and the absence of length seven are covered by the cap-six result. This is a finite, fixed-cap result and does not address unbounded prime gaps.
