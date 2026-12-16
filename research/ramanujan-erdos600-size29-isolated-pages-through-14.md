# Order 62, largest fiber 29: the one-page boards through 14×19 are closed

Continue the [one-exterior exclusion](https://github.com/eliottcassidy2000/math/blob/a3f80e8916b6e0e6bf07bc69cbe14f731a65e9e3/research/erdos600-order62-size29-one-exterior-excluded.md) for the restricted cap-two Schläfli lift. Any competitor above 648 with largest fiber 29 must occupy one marked page. Its three sizes are a,b,29 with a+b=33 and a≤b. The cases a≤14 cannot beat 648. The only untested larger board dimensions in this note are 15×18 and 16×17. This is not a bound for unrestricted [Erdős #600](https://www.erdosproblems.com/600).

For a≤8 the local page bound already suffices. The rest of the census is:

| a | b | anchored | one-axis | lean | both directional shadows | overlap-price survivors |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | 24 | 0 | 0 | 0 | 0 | 0 |
| 10 | 23 | 4 | 0 | 0 | 0 | 0 |
| 11 | 22 | 2,018 | 268 | 0 | 0 | 0 |
| 12 | 21 | 5,881 | 4,027 | 0 | 0 | 0 |
| 13 | 20 | 9,597 | 8,108 | 465 | 7 | 0 |
| 14 | 19 | 12,265 | 11,196 | 2,325 | 422 | 298 |

At 14×19 all 298 residual records admit a simultaneous row/column reserve exclusion. Their maximum verified conditional bound is 628. This is not an unconditional 628-edge ceiling for the board: the other records were only screened against 648.

The combinatorial input to the last test is that the same omitted holes must pay both reserve demands. Outside a link of shape u×v, write r=a−u, s=b−v; if each row needs at least l holes and each column m, their combined exterior bill is at least max(lr, ms, lr+ms−rs). Subtract only the r×s corner that the two charges can actually share. This is the same named-resource distinction as the [Ferrers null reserve](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-null-reserve-and-exact-coefficient-carry.md), and is stronger than optimizing the two reserve payments on separate layouts.

## Replay

Use the [shared proof functions through F](https://github.com/eliottcassidy2000/math/blob/3e303fea6c96feb1a354ef672292cb3fb9628ff1/research/erdos600-order62-size30-minimum-hole-reserve-replay.js). Replace the original driver at its final call to anchored(14,18,30,648) by:
```js
const want=[[0,0,0,0,0],[4,0,0,0,0],[2018,268,0,0,0],
            [5881,4027,0,0,0],[9597,8108,465,7,0],[12265,11196,2325,422,298]];
let peak=0,priced=0;
for(let a=1;a<=14;a++){
 const b=33-a,c=29,L=648;
 if(local(a,b,c)<=L){if(a>=9)throw Error('screen');continue;}
 if(a<9)throw Error('local screen');
 records.length=0;anchored(a,b,c,L);
 const counts=[records.length,0,0,0,0];
 for(const w of records){
  const [a,b,c,x,U,V,E,J]=w;
  if(!F.every(fn=>fn(w)>L&&fn([b,a,c,x,V,U,E,J])>L))continue;counts[1]++;
  if(LPleanPlain(w)[0]<=L)continue;counts[2]++;
  if(LPlean(w)[0]<=L)continue;counts[3]++;
  if(LP(w)[0]<=L)continue;counts[4]++;
  const T=dual(w,L,true),r=deriveMin(w,T);
  if(!r)throw Error('conditional pricing not replayed');
  const [mins]=r,z=LP(w,minType(w,T,mins),-1,-1,mins)[0];
  if(z>L)throw Error(JSON.stringify([w,mins,z]));
  priced++;peak=Math.max(peak,z);
 }
 if(String(counts)!==String(want[a-9]))throw Error(JSON.stringify([a,counts]));
}
if(priced!==298||peak!==628)throw Error(JSON.stringify([priced,peak]));
```
Floating LP pivots only propose the price vector; the common functions verify the upper bound using rounded nonnegative prices and the residual on every type.
