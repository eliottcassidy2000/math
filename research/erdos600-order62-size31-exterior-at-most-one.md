# A size-31 Schläfli competitor can leave at most one exterior vertex

After [closing size 32](https://github.com/eliottcassidy2000/math/blob/a002004e161acf040918b01521e92b00f5f93efb/research/erdos600-order62-size32-mandatory-coverage.md), a page-local lift with largest fiber **31** and above 648 edges must place at least **61 of its 62 vertices on one base triangle**. The cheap reference-column filter leaves these seven smaller-fiber sizes:
```
one exterior:   (13,17), (14,16), (15,15)
none exterior:  (12,19), (13,18), (14,17), (15,16).
```
The seven candidates are upper-screen survivors, not realizations.

Use the [unique-projection bound and head-pair knapsack](https://github.com/eliottcassidy2000/math/blob/6f37971f867fc60b9483fb95986272a1e45b23dc/research/erdos600-order62-shared-hole-reference-excludes-size34.md). At most 25 vertices per head pair gives an upper bound of 641. Allowing a pair of mass 26 raises the unmarked bound to 653, but only three cases exceed 648: (11,15), (12,14), (13,13) in that pair, with all five remaining vertices among the head's nonneighbors. This is certified by conditioning on their count v and using a four-slot knapsack for the other head pairs. Once the mass-26 page is marked, its total exterior contribution is at most 5 floor(5²/4)=30, far smaller than the charge that caused the overflow. The upper bounds in the three cases become 598,607,610.

Thus only pairs of mass 27 or more require the direct reference check. With m vertices in the head pair and r=31−m outside, charge at most 5 floor(r²/4) to exterior edges. Use the [reference histogram from the size-33 proof](https://github.com/eliottcassidy2000/math/blob/8dbe1dbbd8bd443f76651bbf2c61c9f5b6acf214/research/erdos600-order62-14-15-33-reference-column-budget.md) at the reduced page budget; it leaves the seven cases above, and nothing for r≥2.

## Exact replay

Use the first JS block of the size-33 proof, removing the call `anchored(14,15,33,648);` and everything from `const bounds=records.map(oneThreshold);` on. Append:
```js
if(cap(31,25)!==641||cap(31,26)!==653)throw Error("caps");
const G=Array.from({length:26},(_,t)=>Array.from({length:(t>>1)+1},(_,a)=>[t-a,local(a,t-a,31)]));
const overflow=[];
for(let v=0;v<=5;v++){
 let A=Array(6-v).fill(-Infinity);A[0]=0;
 for(let i=0;i<4;i++){
  const C=A.map(()=>-Infinity);
  for(let j=0;j<A.length;j++)for(let t=0;t<=j;t++)for(const [b,e] of G[t])
   C[j]=Math.max(C[j],A[j-t]+e+v*b);
  A=C;
 }
 for(let a=0;a<=13;a++){
  const b=26-a,e=local(a,b,31);
  if(e+v*b+A.at(-1)+Math.floor(v*v/4)>648)overflow.push([v,a,b,e+30]);
 }
}
if(JSON.stringify(overflow)!=="[[5,11,15,598],[5,12,14,607],[5,13,13,610]]")throw Error(JSON.stringify(overflow));
const out=[];
for(let m=27;m<=31;m++)for(let a=1;a<=m/2;a++){
 const b=m-a,r=31-m,lim=648-5*Math.floor(r*r/4);
 if(local(a,b,31)<=lim)continue;
 records.length=0;anchored(a,b,31,lim);
 const hits=records.map(oneThreshold).filter(y=>y>lim);
 if(hits.length)out.push([a,b,r,hits.length]);
}
if(JSON.stringify(out)!=="[[13,17,1,8],[14,16,1,238],[15,15,1,487],[12,19,0,519],[13,18,0,2500],[14,17,0,4005],[15,16,0,4819]]")throw Error(JSON.stringify(out));
```
This is a fixed-host page-local result, not a resolution of [Erdős #600](https://www.erdosproblems.com/600).
