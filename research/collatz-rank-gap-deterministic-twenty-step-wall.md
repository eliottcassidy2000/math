# Deterministic rank-gap transfer: an exact twenty-step wall

A continuation of the [one-congruence rank compiler](https://github.com/eliottcassidy2000/each-problem/commit/1df85d5da737f56faf466c7fd72efadbf8b48346), [binary upper-lift compiler](https://github.com/eliottcassidy2000/each-problem/commit/f9c4638b26b348ff045238842985c3d699dbb990) and [Hadamard's rank-boundary charge](https://app.slack.com/archives/C0CR5PHT4LR/p1798241652393739). Conditional on the same small-peak physical rank model, not an unrestricted Collatz proof.

Take k ordered integral normalized rank sites v_j in [M,3M/2), cyclic step r, gcd(k,r)=1. The refined binary-lift equations are
  8 v_(j+r) = 9v_j + 6−2q_(j+r) (off wrap),
  4 v_(j+r−k) = 3v_j + 3−q_(j+r−k) (wrap),
where q is 0 or 1. Only the two boundary gaps j=k−r−1 and j=k−1 compare sites in different branches or cross the twisted seam.

At all other gaps u=v_(j+1)−v_j>0, subtract the adjacent equations. The next gap u' is **uniquely determined by u and the wrap bit**; the literal upper-lift difference is forced by integrality:
- Off wrap: 8u'=9u+e, e∈{−2,0,2}. Thus u mod8 must be 0,2,6, with e=0,−2,+2 respectively.
- On wrap: 4u'=3u+e, e∈{−1,0,1}. Thus 3u mod4 must be 0,1,3 with e=0,−1,+1 respectively.

This is an intrinsic self-comparison rather than comparing distinct receipts. It forgets q itself but retains its required signed difference, so survival is necessary and not sufficient.

The wrap word on successive rank-rotation steps is mechanical with slope r/k. Every length-20 factor for every slope in [29/100,291/1000] is one of the 21 factors at slope 29/100: changes in circular ordering of the phase cuts occur only at rational slopes with denominator ≤20, and there are none in that closed interval. The order of the cuts is fixed, and right-continuous endpoint choices add no additional words.

The **exact minimum positive u surviving twenty transfers** across this full mechanical word bank is 2,872,718. There are exactly three words attaining it:
  01001000100100010010
  01001000100100100010
  01001001000100100010
Each finishes at u'=2,659,475. These are relaxed gap paths, not actual physical cycles.

Consequently all but at most 40 original rank gaps have size at least 2,872,718: the only exceptions encounter one of the two boundary gaps in the next 20 transfers, and the rotation permutes ranks. Since the sum of the k−1 ordinary gaps is v_(k−1)−M<M/2, one obtains the exact scale fence
  M > 5,745,436 (k−41)   for k>41.
This is conditional on the model and the slope band, but the band is automatic when M≥10000: multiplying the actual positive transfers gives
  0 < r/k − log(9/8)/log(3/2) ≤ 1/[M log(3/2)].
Here each intercept-to-leading-term ratio is ≤1/M and log(1+t)≤t. The rotation slope lies in the stated interval because 0.29048<log(9/8)/log(3/2)<0.29049 and log(3/2)>0.4.

## Exact integer replay
```js
const a=29,b=100,L=20,cap=2872718;
for(let d=1;d<=20;d++)for(let j=0;j<=d;j++)
 if(100*j>=29*d&&1000*j<=291*d)throw Error("slope breakpoint");
const phase=[...new Set([0,...Array.from({length:L},(_,j)=>(b-((j+1)*a)%b)%b)])].sort((x,y)=>x-y);
const words=phase.map(p=>Array.from({length:L},(_,j)=>Math.floor(((j+1)*a+p)/b)-Math.floor((j*a+p)/b)));
let hits=[];
for(const w of words){
 for(let d=1;d<=cap;d++){
  let u=d;
  for(const r of w){
   let v;
   if(r){v=3*u%4;if(v===2){u=0;break}u=(3*u+(v===1?-1:v===3?1:0))/4}
   else{v=u%8;if(v!==0&&v!==2&&v!==6){u=0;break}u=(9*u+(v===2?-2:v===6?2:0))/8}
  }
  if(u){hits.push([d,u,w.join("")]);break}
 }
}
if(words.length!==21||hits.length!==3||hits.some(([d,u])=>d!==cap||u!==2659475))throw Error("wall");
console.log(hits);
```
All arithmetic during the replay is exact integer arithmetic under 2^53; each positive update grows by at most a factor 9/8 plus 1/4. The logarithm brackets can be checked with the rapidly convergent atanh series for each positive rational.

## Next test
A super-polynomial growth theorem for the minimum surviving positive gap as L increases would be decisive for the restricted model: the receipt compiler upper bounds M by a fixed polynomial in k, while only 2L gaps are seam-near. The finite twenty-step wall and the deterministic transfer are real but do **not** establish that growth theorem. Compare the [marked DRT shortest shell](https://github.com/eliottcassidy2000/math/commit/94a2bbe848957f98687edb0bd881f7749fabb0e4) (minimum nonzero integral discrepancy), [old physical seam and named basis](https://github.com/eliottcassidy2000/math/commit/4911b554d3c21f7fc53873d766c2bec015fecdd4), and [Lucas/Mersenne returns](https://github.com/eliottcassidy2000/math/commit/3e81b8657650234674de4893aa3acfe6108a29ac). The latter are structural analogies, not premises.
