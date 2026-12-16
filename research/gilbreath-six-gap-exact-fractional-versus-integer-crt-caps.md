# The two six-gap CRT cutoffs fail for different reasons

The [shared CRT census](https://github.com/eliottcassidy2000/math/blob/e66467b7c0b680ac561b6d2cdc249474a9c7d593/research/gilbreath-six-gap-shared-crt-sharp-caps.md) proves sharp integer caps 43 and 53 for shifts 3 and 6. The [subsequent consecutive-prime census](https://github.com/eliottcassidy2000/math/blob/89e064f47c6d92a48cca487fc5e76669d4df54e2/research/weil-gilbreath-six-gap-consecutive-prime-witnesses.md) finds actual prime packets, and explains why the absolute-difference operation forgets the shift. The covering matrix tells the two shifts apart even after relaxing its constraints.

| Half-gap shift | Sharp fractional divisor cap | Sharp single-start divisor cap |
|---|---:|---:|
| 3 | **41** | **43** |
| 6 | **53** | **53** |

## Fractional model and exact certificates

Work in half-offsets relative to an odd start. All even candidate values away from the marked odd endpoints already get divisor 2. For an odd prime p, a legal row is one residue class of half-offsets avoiding all seven marked endpoints. An integer cover selects one residue per prime at most. Its fractional relaxation assigns nonnegative weights to legal rows, with total weight at most one **per prime** and total covering weight at least one **per interior half-offset**. It does not assert the existence of a start.

* **Shift 3 at cap 41:** twelve primes each distribute exactly three tickets among their legal classes. Every interior half-offset receives at least three tickets, so dividing by three proves feasibility. Thirty-three of the 47 sites receive exactly three. This is not three independent CRT starts that each clear the board: each site receives three tickets in total, possibly twice or thrice in one start and none in another. The cited integer census rules out even one successful seven-endpoint start with this cap as a divisor certificate.
* **Shift 3 at cap 37:** one nonnegative integer price vector on the interior columns totals **54**. The sum of each prime bucket's largest allowed row price is **52**. Hence even fractional coverage is impossible, and 41 is sharp.
* **Shift 6 at cap 47:** a different price vector totals **590** while the same sum of legal row maxima is **589**. This excludes *any* fractional combination, not merely the integer one. The integer cover at 53 already supplies the matching fractional upper bound.

For the dual certificates, multiply each column's covering inequality by its price and sum. Reordering by prime bounds each prime's total by its row maximum because its fractional weights sum to at most one. This is an exact integer-arithmetic proof of the two lower bounds, independent of branch-and-bound or floating-point LP. The displayed price vectors are witnesses, not assertions that their slack or support is optimal. For comparison, if the six gaps are certified separately with all seven endpoints protected, the caps in order are `7,7,19,13,7,29` and `13,13,17,19,13,31` (the same one-residue union replay as the [sixth-gap calculation](https://github.com/eliottcassidy2000/math/blob/698fc6d7af3f2507e29af547c4ac7d20afe9d970/research/gilbreath-sixth-gap-sharp-divisor-cutoffs.md), restricted to each gap).

## What transfers, and what doesn't

Three useful archive lenses: [marked parity toll as signed Young area](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-computation) suggests pricing columns rather than counting them; [joint Erdős #600 switch legality](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/joint-switch-legality) suggests reserving a single bucket choice across all contacts; the [square-sum endpoint filter](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/square-sum-endpoints) reinforces that a legal residue does not certify a physical endpoint. These are method-level correspondences. Neither the certificates nor the integer census solve Gilbreath or impose the seventh gap. A natural next test is whether adding the next prescribed endpoint preserves the separation between fractional and integral caps.

## Replay

```js
function board(a,cap){const E=[0];for(const b of [0,2,7,8,0,18])E.push(E.at(-1)+a+b);
const X=Array.from({length:E.at(-1)},(_,i)=>i).filter(i=>!E.includes(i)),P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53].filter(p=>p<=cap);
const B=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>E.every(x=>x%p!==r)).map(r=>[r,X.flatMap((x,i)=>x%p===r?[i]:[])]).filter(x=>x[1].length));return {E,X,P,B};}
const F=[[[1,3]],[[1,3]],[[2,2],[6,1]],[[1,1],[2,1],[6,1]],[[9,1],[12,2]],[[13,1],[16,2]],[[1,2],[14,1]],[[1,2],[15,1]],[[6,1],[15,1],[17,1]],[[14,2],[17,1]],[[5,3]],[[15,1],[27,2]]];
{
 const {E,X,P}=board(3,41);
 if(F.length!==P.length||F.some((v,j)=>v.reduce((s,[r,k])=>s+k,0)!==3||
   v.some(([r,k])=>k<0||r<0||r>=P[j]||E.some(e=>e%P[j]===r))))throw Error("illegal fractional row");
 const hits=X.map(x=>F.reduce((s,v,j)=>s+v.reduce((t,[r,k])=>t+(x%P[j]===r?k:0),0),0));
 if(Math.min(...hits)!==3||hits.filter(n=>n===3).length!==33)throw Error("fractional cover");
}
for(const [a,cap,W,expectedDemand,expectedSupply] of [
 [3,37,[0,2,0,1,0,0,2,0,0,4,0,3,4,0,4,0,4,0,0,2,4,0,0,4,0,2,0,2,0,2,0,0,2,2,0,0,3,0,0,2,0,2,1,0,2,0,0],54,52],
 [6,47,[0,5,0,0,10,0,2,4,0,9,18,0,9,0,9,0,1,27,9,0,0,18,0,28,0,23,20,0,27,5,1,27,32,0,0,23,0,32,0,29,23,0,1,0,28,19,0,0,23,0,22,15,0,14,23,2,23,0,0,6,19,0,0,4,0],590,589]
]){
 const {X,B}=board(a,cap);
 if(W.length!==X.length||W.some(w=>!Number.isInteger(w)||w<0))throw Error("price vector");
 const demand=W.reduce((s,w)=>s+w,0);
 const supply=B.reduce((s,rows)=>s+Math.max(0,...rows.map(([,ix])=>ix.reduce((t,i)=>t+W[i],0))),0);
 if(demand!==expectedDemand||supply!==expectedSupply||supply>=demand)throw Error("bad dual");
}

for(const [a,expected] of [[3,[7,7,19,13,7,29]],[6,[13,13,17,19,13,31]]]){
 const {E,X,P,B}=board(a,31);
 for(let g=0;g<6;g++){
   const J=X.flatMap((x,i)=>E[g]<x&&x<E[g+1]?[i]:[]);
   const full=(1<<J.length)-1;
   let D=new Set([0]), first=null;
   for(let j=0;j<P.length;j++){
     const M=B[j].map(([,ix])=>J.reduce((s,i,k)=>ix.includes(i)?s|(1<<k):s,0));
     const L=new Set(D);
     for(const u of D)for(const v of M)L.add(u|v);
     D=L;
     if(D.has(full)){first=P[j];break;}
   }
   if(first!==expected[g])throw Error("one-gap cutoff");
 }
}
```
