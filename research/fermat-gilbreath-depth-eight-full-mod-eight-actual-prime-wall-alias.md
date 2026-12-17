# Full mod-eight virtual-wall aliases on actual consecutive primes

Work with nine consecutive odd primes, take their eight **full** gaps, and prepend a virtual 1. This is the depth-eight model of [the equal-span wheel census](https://github.com/eliottcassidy2000/abstract-structures/blob/dff1056db08649d6902c693d22423b9e51ba1d6f/research/gilbreath-virtual-wall-full-residue-alias-sharp-depth-eight.md). The 1 is synthetic; these are not prefixes rooted at the prime 2.

Three distinct clean/rival shape pairs actually occur with every prime below 200 million, with equal span and the whole triangle matching modulo 8. All have the identical seven previous exact wall ones for both shapes, and the two left-wall comparison words agree within each pair. The smallest positive rival height after a mod-eight report for height 1 is **9**, and it occurs.

| Span | Starts (height 1 first) | Apex heights | Common wheel? |
| ---: | --- | --- | --- |
| 66 | 45,821 and 102,730,697 | 1,17 | No: union fills all five classes |
| 86 | 4,822,187 and 31,976,927 | 1,25 | Yes |
| 86 | 188,152,997 and 58,605,887 | 1,9 | Yes |

For the 1/9 pair the eight full gaps are (2,4,8,16,6,18,6,26) and (2,4,8,16,6,18,30,2). The laterals are (2,2,2,2,0,2,2,2) and (2,2,2,2,0,2,2,10). Thus the exact first excursion is at the same address as a final residue match, but only one tape really exits height 1. Their union of relative prime offsets is {0,2,6,14,30,36,54,60,84,86}, with at least one missing class modulo every prime. This does not mean the two forms share their actual starting residue at every wheel prime. It means the union is admissible.

There is a useful opposite example: the smaller span-66 pair also has both shapes realized, despite the **combined** wheel being impossible. A common phase is stronger than existence of independent starts and must not be imposed in a scan for arbitrary two actual blocks.

## Exhaustive cutoff

Sieve every odd prime through 200,000,000 and form every complete nine-prime window. Reject a gap word as soon as a previous wall entry differs from 1; group the remaining words by span and every triangle cell mod q; within a group retain the earliest actual occurrence of each raw shape. Pair an apex-1 shape with every apex>1 shape in its group. Large q that are powers of two inherit any absence at q=16. The exact outcomes:
 
| q | Residue keys with apex 1 mod q | Shape pairs | Also pass common wheel |
| ---: | ---: | ---: | ---: |
| 4 | 557 | 458 | 346 |
| 8 | 1368 | 3 | 2 |
| 16 | 1328 | 0 | 0 |
| 32 | 1305 | 0 | 0 |
| 64 | 1302 | 0 | 0 |

All prime sightings refer to complete windows below the finite cutoff. In particular the lack of mod-16 actual aliases here does not refute their admissibility at larger starts. The earlier unconditional family at arbitrary precision is a statement about supplied shapes, not about prime occurrence.

## One marked raw comparison resolves every observed alias

At the 200-million cutoff the three mod-eight aliases have these differing sign addresses, zero-indexed by input row before the fold and left parent column:

| Spans and heights | Differing comparisons |
| --- | --- |
| 66; 1/17 | (0,4), (0,6) |
| 86; 1/25 | (0,5), (0,6), (1,5), (2,4), (3,3) |
| 86; 1/9 | (0,6), (0,7) |

In this finite actual-prime universe, a **single fixed sign read at (0,6)** distinguishes clean from rival after the residue report. It is the unique one-read fixed bank. One flagged erasure requires **four fixed** reads for all three pairs: (0,6) plus one private address from each difference set; excluding that shared read cannot improve the budget. When requiring a common wheel, there are only the two span-86 pairs and the fixed erasure budget is three. With feedback, after seeing the residue report, two reads suffice under one flagged erasure in either model, since the three pairs occupy distinct residue keys. One wrong sign cannot be corrected even with the whole bank, since a pair at distance two survives the common wheel. This differs from the [11 fixed / 6 report-dependent comparison budget on supplied templates](https://github.com/eliottcassidy2000/abstract-structures/blob/7b156b735fbe5d8b2ecfbe94ead3222897816b2e/research/gilbreath-depth-eight-mod-eight-sharp-sign-bank-and-real-prime-pairs.md). That work also verifies the theoretical span minimum 62 on actual prime windows when the cap is lifted just past 202 million. The present certificate is cutoff-dependent. The address tables can be replayed by collecting the signs of each row's consecutive differences for the exact raw words in the table (the finite census returns those words in order).

## Exact replay

```js
function census(M){
const p=new Uint8Array((M+1)>>1);
for(let d=3;d*d<=M;d+=2)if(!p[d>>1])for(let n=d*d;n<=M;n+=2*d)p[n>>1]=1;
const a=[];for(let q=3;q<=M;q+=2)if(!p[q>>1])a.push(q);
function read(g){
 const x=[1,...g], rows=[x.slice()], signs=[];
 for(let k=8;k>0;k--){
  signs.push(Math.sign(x[1]-x[0]));
  for(let i=0;i<k;i++)x[i]=Math.abs(x[i+1]-x[i]);
  if(k>1&&x[0]!==1)return null;
  rows.push(x.slice(0,k));
 }
 return {h:x[0],rows,signs};
}
const B=Array.from({length:5},()=>new Map());
for(let i=0;i+8<a.length;i++){
 const g=[];for(let j=0;j<8;j++)g.push(a[i+j+1]-a[i+j]);
 const r=read(g);if(!r||r.h%4!==1)continue;
 const D=a[i+8]-a[i], start=a[i], word=g.join(",");
 for(let j=0;j<5;j++){
  const m=2**(j+2);if(r.h%m!==1)break;
  const key=D+"|"+r.rows.map(row=>row.map(x=>x%m).join(",")).join(";");
  if(!B[j].has(key))B[j].set(key,[new Map,new Map]);
  const target=B[j].get(key)[+(r.h!==1)];
  if(!target.has(word))target.set(word,{start,g,h:r.h,D,signs:r.signs});
 }
}
const offsets=g=>g.reduce((v,x)=>(v.push(v.at(-1)+x),v),[0]);
const joint=(a,b)=>{
 const u=[...new Set([...offsets(a.g),...offsets(b.g)])];
 return [2,3,5,7,11,13,17].every(p=>new Set(u.map(x=>x%p)).size<p);
};
return B.map(X=>{
 const pairs=[]; for(const [a,b] of X.values())for(const x of a.values())for(const y of b.values())pairs.push([x,y]);
 pairs.sort((a,b)=>a[0].D-b[0].D||Math.max(...a.map(x=>x.start))-Math.max(...b.map(x=>x.start)));
 return {keys:X.size,pairCount:pairs.length,first:pairs[0],jointCount:pairs.filter(([x,y])=>joint(x,y)).length,firstJoint:pairs.find(([x,y])=>joint(x,y)),h9:pairs.find(([x,y])=>y.h===9&&joint(x,y))};
});
}
const R=census(200000000);
if(JSON.stringify(R.map(x=>[x.keys,x.pairCount,x.jointCount]))!=="[[557,458,346],[1368,3,2],[1328,0,0],[1305,0,0],[1302,0,0]]")throw Error("census");
```
