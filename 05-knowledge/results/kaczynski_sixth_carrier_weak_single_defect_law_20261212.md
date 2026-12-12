# The sixth viewpoint shares the same single-defect weak-price law

2026-12-12. Extends [Euler's order-six obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797060141484249) and the [order-five weak calculation](https://github.com/eliottcassidy2000/math/commit/2b90c32b6627c61d09d2d93f634598dc9ae34082).

For the frustrated length-13 roots (2,176,284,596,682,806), the exact weak-bias price at common b, threshold a>sqrt(2), D=b²/(1−b²), is

    a²/(2(1−b²)) · (6+32D/13)/(1+42D/13+192D²/169) − 6,

for all sufficiently small b>0. Exactly eight relative grid points minimize total distance 62. None share a phase simplex, and at each exactly one pair is at distance 6; all other pairs are at 4. Thus the same two-register price rule covers four, five, and six viewpoints in the weak regime, even though the obstructed subbank size increases.

General rule: let k be the number of carriers. If the full set of maximum-total-overlap phases consists of isolated grid points with common off-diagonal cosine w except one edge reduced by δ, the exact sufficiently weak price is

    a²/(2(1−b²)) ·
      [k+D(k(1−w)−(k−2)δ)] /
      [1+D(2+(k−2)w−δ)+D²((1−w)(1+(k−1)w)−δ(1+(k−3)w))] − k.

Indeed the maximum-face theorem forces all sufficiently weak optima onto those isolated points. The weak cost is read by the resolvent on vectors constant in the two defect endpoints and constant in their complement. Its two-by-two matrix is ((1+w−δ,(k−2)w),(2w,1+(k−3)w)); sum the resolvent solution with weights (2,k−2). For k=6 use w=5/13 and δ=4/13. With δ=0 this reduces to the compatible price. This is an exact low-dimensional cost dictionary for a particular phase family, not a reconstruction of all viewpoints from low-order data.

Replay: negacyclic shifts run modulo 26. Independently check every pair has distance at least 4; then each additional pair contributes nonnegative excess over 4 and the pruning is exact.

```js
const orbit=x=>Array.from({length:26},()=>{const z=x;x=((x<<1)&8191)|((x>>12)^1);return z});
const roots=[2,176,284,596,682,806], O=roots.map(orbit);
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)
 if(Math.min(...O[j].map(y=>pop(roots[i]^y)))!==4)throw Error('pair distance');
let grid=[];
function go(v,p,e){
 if(p.length===5){
  const ds=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)ds.push(pop(v[i]^v[j]));
  if(e!==2||ds.filter(x=>x===6).length!==1||ds.filter(x=>x===4).length!==14)throw Error('defect');
  grid.push(p);return;
 }
 for(let j=0;j<26;j++){
  const x=O[p.length+1][j],w=e+v.reduce((a,y)=>a+pop(x^y)-4,0);
  if(w<=2)go([...v,x],[...p,j],w);
 }
}
go([2],[],0);
if(grid.length!==8)throw Error('count');
for(let i=0;i<8;i++)for(let j=0;j<i;j++){
 const d=grid[i].map((x,k)=>(x-grid[j][k]+26)%26);
 if(d.every(x=>x<=1)||d.every(x=>x===0||x===25))throw Error('shared simplex');
}
```
