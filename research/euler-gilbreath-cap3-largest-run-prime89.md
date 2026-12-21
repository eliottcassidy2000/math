# The unique maximal consecutive-prime cap-three run is 3 to 89

The [105-wheel exact three-symbol census](https://github.com/eliottcassidy2000/math/blob/34c24158f210ebdecadeb4d14ab474209d4c49a7/research/euler-gilbreath-three-symbol-fibers-wheel105.md) can be sharpened to an **unconditional global statement about actual consecutive primes**. Here the full prime gaps are bounded by 6.

There is exactly one longest consecutive-prime block subject to that cap: the block **3 through 89**, with **22 gaps**. Every block starting at a prime greater than 11 has at most 18 gaps. Moreover, every all-wheel admissible marked packet has at most 18 gaps, and 18 is attainable for marked-site admissibility. Attainment away from startup for actual consecutive primes is not claimed.

Indeed, start above 11. A 19-gap candidate must survive wheel 105 and so be one of its two literal words:
```
start 11 mod 105: 1212313212331321323
start 16 mod 105: 3231231332123132121
```
For **both** words, the 20 cumulative offsets hit all eleven residues mod 11. Thus no translation can be made of primes above 11. This excludes longer words as well by truncation. For the five smaller possible odd-prime starts the checks are finite: from 3,5,7,11 the run ends at 89, and from 13 onward the bound above applies. If the phrase “all prime starts” includes 2, the initial gap 2→3 has length 1, so the absolute longest block for the full unnormalized prime list is **2 through 89, 23 gaps**. The half-gap model and its uniqueness statement start at the odd prime 3.

The wheel enumeration below also gives six surviving 18-gap candidates at prime 11. Their offsets omit some residue at every prime, since the remaining primes larger than 19 cannot be filled by 19 vertices. Thus the all-wheel ceiling is exactly 18.

```js
const ok=x=>x%3&&x%5&&x%7;
let R=[];for(let r=1;r<105;r++)if(ok(r))R.push([r,0,"",[0]]);
const A=[];
for(let n=1;n<=20;n++){
 const U=[];
 for(const [r,s,w,L] of R)for(let g=1;g<=3;g++){
  const y=s+2*g;if(ok(r+y))U.push([r,y,w+g,[...L,y]]);
 }
 R=U;
 if(n>=18){
  const live=R.filter(([, , ,L])=>[11,13,17,19].every(q=>new Set(L.map(x=>x%q)).size<q));
  A.push([n,R.length,live.length]);
 }
 if(n===19&&JSON.stringify(R.map(([r,s,w])=>[r,w]))!=='[[11,"1212313212331321323"],[16,"3231231332123132121"]]')throw Error("words");
 if(n===19&&R.some(([, , ,L])=>new Set(L.map(x=>x%11)).size!==11))throw Error("mod11");
}
if(A.join()!=="18,16,6,19,2,0,20,0,0")throw Error("census");
const P=[];for(let p=3;p<=97;p+=2)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q))P.push(p);
if(P.indexOf(89)!==22||P.at(-1)!==97||P.slice(1,-1).some((p,i)=>p-P[i]>6))throw Error("startup");
```
The adjacent-switch ambiguity at length 18 on the smaller wheel cannot be moved to an all-wheel admissible packet at that length: **both** of its marked words also fill all residues mod 11. This is a strict separation of reversibility at a chosen wheel and actual occurrence at a globally optimal cap.
