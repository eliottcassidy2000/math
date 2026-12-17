# Width-thirteen Gilbreath pools: minimizing peak physical use of any gap

The [physical-length result](https://github.com/eliottcassidy2000/math/blob/92abfb934b43f19dfcee68966e858007947444be/research/hardy-gilbreath-pooled-read-physical-length-budget.md) charges each gap participation and minimizes the sum. A complementary hardware constraint is the **peak load**: how many reports can use the same physical gap? This is a fan-out restriction, not the number of gaps used by a pool, and not a claim to correct a shared raw-gap error. Each raw pool and its complement are equivalent as reports with the pinned total, but their physical realizations have different loads. One may select either legal side, not both as distinct sensors.

| Distance | Arbitrary pools: min reads | Best peak at min reads and min total charge | Absolute min peak | Charge attaining min peak at min reads |
|---|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 |
| 2 | 2 | 2 | 1 | 4 |
| 3 | 4 | 2 | 2 | 6 |
| 4 | 5 | 2 | 2 | 9 |
| 5 | 7 | 4 | 3 | 13 |
| 6 | 8 | 5 | 4 | 16 |
| 7 | 11 | 5 | 5 | 18 |
| 8 | 14 | 5 | 5 | 24 |

| Distance | Intervals: min reads | Best peak at min reads and min total charge | Absolute min peak | Charge attaining min peak at min reads |
|---|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 |
| 2 | 3 | 1 | 1 | 4 |
| 3 | 5 | 3 | 2 | 8 |
| 4 | 7 | 4 | 3 | 13 |

At interval distance 3 (one wrong report), the unique peak-two minimum bank is **{5}, {5,6,7}, {8}, {7,8}, {9}**. It comes from the minimum-charge bank by replacing {8,9} with its longer complement {5,6,7}; total charge rises from 7 to 8 but the most-used gap drops from three appearances to two. The same replacement at distance 4 trades charge 12 for 13 and peak four for three. At arbitrary distance 4, in contrast, the peak-two bank **{5,7}, {5,8}, {7,8}, {6,9}, {9}** still uses the original minimum total charge of 9. All peak optima can use the already minimal number of sensors; reducing peak sometimes costs participations, never an extra report in this carrier.

## Exact census

Use the [three-anchor distance law](https://github.com/eliottcassidy2000/math/blob/bd62b6cb599ffba088b822c8b9a00aba75874f6f/research/gilbreath-width-thirteen-optimal-pooled-gap-read-fault-law.md). After canonicalizing a pool to exclude gap 9, the worst-case distance is the minimum of coverage counts at gaps 5, 7, 8. This canonicalization updates the distance, not the physical load. There are 15 nontrivial equivalence classes among the five hidden slots. For each, the state is unused, physically read on one side, or physically read on the other (only contiguous realizations in the interval model). The enumeration below compares exact integer loads over every state, including longer physical representatives. The final column of each replay row counts banks attaining the triple optimum in order peak, reads, charge.

```js
const pop=x=>{let f=0;for(;x;x&=x-1)f++;return f;};
const all=Array.from({length:15},(_,i)=>[i+1,[i+1,31^(i+1)]]);
function interval(x){while(x&&!(x&1))x>>=1;return (x&(x+1))===0;}
const intervals=all.map(([x,b])=>[x,b.filter(interval)]).filter(x=>x[1].length);
function run(T){
 const L=new Uint8Array(5), A=new Uint8Array(3), best=Array.from({length:9},()=>null), min=[], H=Array.from({length:9},()=>new Map());
 const chosen=[];
 function go(i,c,n){
  if(i===T.length){
   const d=Math.min(A[0],A[1],A[2]); if(!d)return; const peak=Math.max(...L);
   for(let j=1;j<=d;j++){
    const key=n*100+c;let p=H[j].get(key);
    if(!p||peak<p[0])H[j].set(key,[peak,1,chosen.slice()]);else if(peak===p[0])p[1]++;
    const k=peak*10000+n*100+c,old=best[j];
    if(!old||k<old[0])best[j]=[k,1,chosen.slice()];else if(k===old[0])old[1]++;
   }return;
  }
  go(i+1,c,n);
  const [m,B]=T[i];for(let j=0;j<3;j++)A[j]+=!!(m&[1,4,8][j]);
  for(const b of B){for(let j=0;j<5;j++)L[j]+=(b>>j)&1;chosen.push(b);go(i+1,c+pop(b),n+1);chosen.pop();for(let j=0;j<5;j++)L[j]-=(b>>j)&1;}
  for(let j=0;j<3;j++)A[j]-=!!(m&[1,4,8][j]);
 }
 go(0,0,0);
 return best.slice(1).map((q,i)=>{
  if(!q)return null;let [k,num,ids]=q;
  let nmin=Math.min(...[...H[i+1].keys()].map(x=>Math.floor(x/100))),cmin=Math.min(...[...H[i+1].keys()].map(x=>x%100));
  let [p0,c0,b0]=H[i+1].get(100*nmin+cmin);
  const z=(x)=>Array.from({length:5},(_,j)=>(x>>j&1)?j+5:null).filter(x=>x!==null).join('');
  return {d:i+1,nmin,cmin,peakAtBoth:p0,atBothBank:b0.map(z),peak:Math.floor(k/10000),n:Math.floor(k%10000/100),c:k%100,ways:num,bank:ids.map(z)};
 });
}
const result=[run(all),run(intervals)].map(rows=>rows.filter(Boolean).map(r=>[r.d,r.nmin,r.cmin,r.peakAtBoth,r.peak,r.n,r.c,r.ways]));
if(JSON.stringify(result)!==JSON.stringify([[[1,1,1,1,1,1,1,1],[2,2,3,2,1,2,4,1],[3,4,6,2,2,4,6,3],[4,5,9,2,2,5,9,1],[5,7,12,4,3,7,13,3],[6,8,15,5,4,8,16,4],[7,11,18,5,5,11,18,1],[8,14,24,5,5,14,24,1]],[[1,1,1,1,1,1,1,1],[2,3,4,1,1,3,4,1],[3,5,7,3,2,5,8,1],[4,7,12,4,3,7,13,1]]]))throw Error(JSON.stringify(result));
```
