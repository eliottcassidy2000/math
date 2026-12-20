# Two bad raw triples invisible to every pair check on the actual row-110 fixture

[The size-two query census](https://github.com/eliottcassidy2000/math/blob/fe2325339f3ebb7bc04c5e6e9d1614b3f5f1e087/research/heraclitus-gilbreath-row110-adaptive-query-two-site-obstructions.md) checks a restricted family of alternative tapes. On the same actual prime reference, **bands and parity alone** admit genuinely higher-order obstructions. Use the standard four-wide bands starting at 3 (1 and 2 fixed), the first 262,144 half-gaps, and no additional prime-wheel or endpoint observation. Indices below are zero-based.

| Changed raw indices | Actual heights → allowed alternatives | Change in row 110 when all three flip |
|---|---|---|
| 106285, 106287, 106289 | (3,10,3) → (5,8,5) | Exactly cell 106262: 0→2 |
| 118502, 118516, 118518 | (14,9,6) → (12,7,4) | Exactly cells 118493 and 118495: 0→2 in both |

Every one of the seven proper subsets of each triple, including no edits, preserves the **entire** reference row 110. So these are two inclusion-minimal false supports of size three; the first changes just one target cell, whereas the second breaks the odd binary lane itself. All eight completions in each local experiment keep the earlier left wall, since their earliest changed raw index is far to the right of its depth-110 dependency cone.

For either isolated three-coordinate product, the output distinguishes “all three changed” from “at least one unchanged.” Thus on the true transcript one exact read is necessary and sufficient, whereas the singleton-and-pair obstruction graph would predict zero. Worst-case target acquisition on that three-coordinate product needs all three named reads (follow the all-flipped branch); these are not claimed to increase the proven full-tape lower bound by two.

**Why this does not contradict the 47-wheel result.** In [Neményi’s stronger linked-wheel model](https://github.com/eliottcassidy2000/math/blob/47b46cb76da276cdd251b0cf62e11d426f387f78/research/nemenyi-gilbreath-row110-exact-four-pair-omission-matching.md), the 47-wheel forces the actual terminal prime, and a pair matching certifies the full finite seed. The two triples here shift the terminal prime by +4 and −12 respectively; neither is a valid alternative in that stronger model. More generally three flips of ±2 in half-gap units cannot sum to zero. The distinction is that the pair model is sufficient for that linked arithmetic promise but fails already on the same measured reference if the independent raw bands are all that is supplied.

## A lower bound when endpoints and mod 3 and 5 are added

One cannot conclude that a hidden four-edit obstruction reappears as soon as the endpoint makes all edits even in number. With the true endpoints and baseline tests at 3 and 5, every bad tape whose support is inclusion-minimal is either a bad primitive two-edit excursion, or has **at least three primitive excursions and six raw edits**. Indeed a bad constituent would be a smaller admissible bad support. [Every single excursion of at least four edits is clean](https://github.com/eliottcassidy2000/math/blob/c5a3c8d35a9969fc98d2afc50a2204879dcb895f/research/erdos-gilbreath-row110-all-primitive-wheel-excursions-mod3-5.md), and [any two individually clean excursions compose](https://github.com/eliottcassidy2000/math/blob/168811014cc209b72f827044d47fa13d443d8bef/research/heraclitus-gilbreath-row110-two-clean-primitive-excursions-compose.md) on this fixture. A six-edit obstruction, if any, must therefore use three individually clean two-edit excursions. This is a reduction and a lower bound on possible higher-order supports, not an existence claim.

## Exact replay

Each affected row-110 cell has an input support in the displayed local strip; outside it no output can change. The replay computes all eight subsets separately by integer absolute differences.

```js
const N=262144,D=110,P=[],S=new Uint8Array(3700000);
for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){
 P.push(p);for(let j=p*p;j<S.length;j+=p)S[j]=1;
}
if(P.at(-1)!==3681151)throw Error("fixture");
const expected=[[[106262,0,2]],[[118493,0,2],[118495,0,2]]];
for(const [k,I] of [[0,[106285,106287,106289]],[1,[118502,118516,118518]]]){
 const a=I[0]-D,b=I[2]+D+1,raw=Int16Array.from({length:b-a},(_,i)=>(P[i+a+2]-P[i+a+1])/2);
 function fold(x){for(let t=0;t<D;t++)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x;}
 const base=fold(raw);
 for(let m=0;m<8;m++){
  const x=raw.slice();
  for(let j=0;j<3;j++)if(m>>j&1){const i=I[j]-a;if(x[i]<3)throw Error("band");x[i]+=((x[i]-3)&2)?-2:2;}
  const f=fold(x),diff=[...f].flatMap((y,i)=>y===base[i]?[]:[[i+a,base[i],y]]);
  if(JSON.stringify(diff)!==JSON.stringify(m===7?expected[k]:[]))throw Error([I,m,diff]);
 }
}
```
