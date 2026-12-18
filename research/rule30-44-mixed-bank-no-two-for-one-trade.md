# The named 44-read mixed-fault bank has no two-for-one trade

**Scope:** this note checks residues `{0,1,2,3,4,5,6,7,9,11,13}` only. A [different 44-read parent](https://github.com/eliottcassidy2000/math/blob/8007005782b1727a317f94894f8fe753ac812ed4/research/rule30-43-fixed-reads-one-lie-one-erasure.md), with residues `{0,1,2,4,5,6,8,10,11,12,14}`, does shorten to 43. These are different banks, not conflicting conclusions.

Start from the [44-read bank](https://github.com/eliottcassidy2000/math/blob/d506e6d65f3a7f7e68d4c51a98d2be7153f52f7c/research/rule30-mod16-exact-mixed-error-erasure-table.md) with retained mod-16 residues 0,1,2,3,4,5,6,7,9,11,13 among the 64-grid. It corrects one lie and one flagged erasure because its exact distance is four. No two deletions and one inserted class outside the original bank shorten this bank to 43 at the same distance.

Proof by exact replay: adapt the [48-bank trade verifier](https://github.com/eliottcassidy2000/math/blob/e1c950d661692c88e2f5ae87a96c5cdbb22065fb/research/rule30-periodic-48-no-two-for-one-shortening.md) with these parameters:
* Retain the stated 11 classes mod 16, packed in 44 ascending slots. Use six hash blocks with endpoints floor(44k/6).
* In the bucket stage retain first phase i<16384 and pairs of distance at most five; the resulting map D has 334 entries. Six blocks suffice since the pairs disagree in at most five slots.
* Expand each representative through g=0,1,2,3 simultaneous translations of both phase indices by 16384g. Rotate its disagreement slots by −11g mod 44. There are 1336 comparisons before deduplication. Retaining actual phase names is essential for new offsets.
* Test first deletion slot a<11 and second b>a, by simultaneous translation. If any residual distance is below three, drop the deletion pair. For the others, collect residual distance exactly three. There are 199 such eligible deletion pairs and the smallest list has 32 comparisons. Check every non-old class from 0 through 65535: none separates every pair on any list.

For convenience, after preparing D with entries [i,j,lowMask,highMask,distance], W and the physical offset list S, the direct final replay is:
```js
const T=[];
for(const [i,j,l,r,d] of D.values())for(let g=0;g<4;g++){
 let a=0,b=0;
 for(let k=0;k<44;k++)if(((k<32?l:r)>>>(k&31))&1){
  const z=(k-11*g+44)%44;if(z<32)a|=1<<z;else b|=1<<(z-32);
 }
 T.push([(i+16384*g)&131071,(j+16384*g)&131071,a,b,d]);
}
const old=new Set(S), bit=(r,k)=>((k<32?r[2]:r[3])>>>(k&31))&1;
let eligible=0,min=Infinity;
for(let a=0;a<11;a++)for(let b=a+1;b<44;b++){
 let bad=false;const C=[];
 for(const r of T){
  const h=r[4]-bit(r,a)-bit(r,b);
  if(h<3){bad=true;break;}
  if(h===3)C.push(r);
 }
 if(bad)continue;
 eligible++;min=Math.min(min,C.length);
 for(let t=0;t<65536;t++)
  if(!old.has(t)&&
     C.every(([i,j])=>W[(i+t)&131071]!==W[(j+t)&131071]))
   throw Error('43-read bank');
}
if(D.size!==334||T.length!==1336||eligible!==199||min!==32)throw Error('census');
```
This is a neighborhood result, not a 44-read unrestricted lower bound or a test of other mod-16 optima.
