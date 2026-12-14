# One additional wheel prime splits the mixed-template bridge hierarchy

Take the ten length-38 extremal normalized gap words (four two-hot T, six five-hot F) from [Gauss's mixed-template check](https://github.com/eliottcassidy2000/math/commit/3ef94c37754856940cbe47bd076395451f822c4a). In the wheel through 23, [the exact capacities](https://github.com/eliottcassidy2000/abstract-structures/commit/7cb2e6a664852c7d78bbbedd790a1e4fad339d15) are one at physical cap 34, four at 36 and 38, and unbounded at 40. Add just **prime 29**:

| Physical gap cap | Maximum number of named marks in one strip | Possible two-mark types |
|---:|---:|:---|
| 34 | 1 | none |
| 36 or 38 | 2 | T→F or F→T |
| 40 | 2 | T→F or F→T |
| 42 | 8 | all four |
| 44 | 32 | all four |
| 46 | unbounded | all four |

The exact shortest inter-template seams in half-gap units at physical cap 36 are 2,319,598 for F→T and 2,319,600 for T→F. At cap 40 both directions first attain 2,319,598. At 42 the other two directions appear: F→F needs 24,249,117 and T→T needs 64,579,405 (also their known unrestricted minima). The upper bounds apply to actual consecutive-prime strips with primes above 29 and the indicated gap cap. Attainment is exact for wheel-admissible odd-integer tapes, not asserted for consecutive primes. The counts do not require a hot quota outside the specific marked words.

## Lift the old gaps, not the 3.2-billion-site wheel

Use integer half-coordinates from the mixed-template note, with units modulo the odd wheel modulus. Let Q=111,546,435 be the old period and p=29. The old maximum unit gap in half-coordinates is 20<p. In removing multiples of p, no two consecutive old units can be removed (their difference would be at least p). Thus every new unit gap is either an unchanged old unit gap or the sum of two consecutive old gaps, obtained by removing their common unit.

For each consecutive old triple u<v<w, the latter gap w-u occurs in precisely the old lift k mod p with v+kQ≡0 mod p. The old gaps longer than a given cap separately yield unavoidable cuts in all p lifts; some endpoints may have been removed, but the cuts remain valid. Checking these two types is exact. In particular there are 272 gaps of length 21, 12 of length 22 and 2 of length 23 in the new period (each of these is a new merged gap). This avoids allocating or scanning the entire wheel of period 3,234,846,615. The largest unit gap is 23, which explains the ultimate recurrence threshold.

CRT over the ten template offset sets yields 46 distinct allowed starts in the new period (72 start/label pairs). Overlapping or abutting literal words are already inadmissible through 23 by the mixed-template check. In a component after removing the cuts, select the earliest start, then successively the earliest start strictly more than 108 half-units after the preceding, since all marks span 108. This is exact earliest-finish interval scheduling. For each selected mark, retain precisely its desired sites inside its 108-unit interval, omitting intermediate wheel units there; all its internal steps are already ≤10 in half-coordinates. Bridge between marks by walking every available unit. Hence the bound from the scheduling procedure is attainable on the wheel. At cap 46 repeat any mark one full wheel period later, with its bridge, to get unboundedly many.

At half-caps 17,18,19,20,21,22 the nonempty components have respective histograms of scheduling capacities
```
{1:40}, {1:36,2:2}, {1:36,2:2}, {1:28,2:6},
{1:4,2:1,3:4,7:2,8:1}, {8:1,32:1}.
```
For the shortest directed seam in each component, just keep the latest compatible prior start of each type. This gives the direction table above.

## Exact replay

```js
const tapes=["01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012","01012021012232212340134343210123210542","01012021012232216120134343210123210542","01012021012232212520134343210123210542","24501232101234343104321223221012021010","24501232101234343102161223221012021010","24501232101234343102521223221012021010"];

function nextWheel(tapes,P,p){
 const O=tapes.map(w=>{let v=0;return [0,...[...w].map(a=>v+=1+ +a)]});
 const A=O.map(()=>[0]);let Q=1;
 for(const q of P.concat(p)){const inv=Array.from({length:q},(_,r)=>r).find(x=>Q*x%q===1);
  for(let i=0;i<O.length;i++){const U=Array.from({length:q},(_,r)=>r).filter(x=>O[i].every(y=>(x+y)%q));A[i]=A[i].flatMap(r=>U.map(y=>r+Q*((y-r%q+q)*inv%q)));}
  Q*=q;
 }
 const map=new Map();for(let i=0;i<A.length;i++)for(const v of A[i]){const r=map.get(v)??[];r.push(i);map.set(v,r);}
 const B=Q/p,arr=new Uint8Array(B);for(const q of P)for(let j=0;j<B;j+=q)arr[j]=1;
 const inv=Array.from({length:p},(_,r)=>r).find(x=>B*x%p===1);
 let old=-1,prev=1,largest=0,orig=0,bars=[];
 for(let x=2;x<=B+1;x++){
  if(arr[x%B])continue;orig=Math.max(orig,x-prev); if(x-prev>17)for(let k=0;k<p;k++)bars.push([(prev+B*k)%Q,(x+B*k)%Q,x-prev]);
  if(old!==-1){const d=x-old;if(d>17){const s=B*((p-prev%p)*inv%p);bars.push([(old+s)%Q,(x+s)%Q,d]);}largest=Math.max(largest,d);}
  old=prev;prev=x;
 }
 if(orig>=p)throw Error("deleted units may be adjacent");
 // The omitted u=1 is equivalent to u=B+1, which needs its actual next unit.
 let next=B+2;while(arr[next%B])next++;
 const d=next-old,s=B*((p-prev%p)*inv%p);
 if(d>17)bars.push([(old+s)%Q,(next+s)%Q,d]);
 largest=Math.max(largest,d);
 const obs=[...map].sort((a,b)=>a[0]-b[0]),R={},histo={};
 for(const v of bars)histo[v[2]]=(histo[v[2]]??0)+1;
 for(let b=17;b<=largest;b++){
  let bar=bars.filter(x=>x[2]>b).sort((x,y)=>x[1]-y[1]), cyclic=!bar.length, cut=cyclic?0:bar[0][1];
  const hard=bar.slice(1).map(x=>x[1]);if(!cyclic)hard.push(cut+Q);else hard.push(2*Q);
  const sites=obs.concat(obs.map(([x,t])=>[x+Q,t])).filter(([x])=>x>=cut&&x<(cyclic?2*Q:cut+Q));
  let max=0,witness=[],block=[],idx=0;const best={},hist={};
  function emit(){
   if(!block.length)return;
   let chain=[];for(const z of block)if(!chain.length||z[0]>chain.at(-1)[0]+108)chain.push(z);
   if(chain.length>max){max=chain.length;witness=chain;}
   hist[chain.length]=(hist[chain.length]??0)+1;
   let k=0,head=[null,null];
   for(const [v,ts] of block){
    while(k<block.length&&block[k][0]+108<v){
     const [x,ps]=block[k++];for(const i of ps)head[+(i>=4)]=[x,i];
    }
    if(cyclic&&v<Q)continue;
    for(const h of head)if(h){const [x,i]=h;for(const j of ts){const key=(i<4?"T":"F")+(j<4?"T":"F");const q=v-x-108;
     if(!best[key]||q<best[key][0])best[key]=[q,x%Q,v%Q,i,j];}}
   }
   block=[];
  }
  for(const a of sites){while(a[0]>=hard[idx]){emit();idx++;}block.push(a);}
  emit();R[b]={max:cyclic?"unbounded":max,witness:cyclic?[]:witness,hist:cyclic?{}:hist,best};
 }
 return {Q,heads:obs.length,byType:[A.slice(0,4).flat().length,A.slice(4).flat().length],largest,histo,R};
}

const z=nextWheel(tapes,[3,5,7,11,13,17,19,23],29);
if(z.Q!==3234846615||z.heads!==46||z.largest!==23||
 JSON.stringify([17,18,19,20,21,22,23].map(k=>z.R[k].max))!=='[1,2,2,2,8,32,"unbounded"]')
 throw Error("hierarchy");
if(z.histo[21]!==272||z.histo[22]!==12||z.histo[23]!==2||
 z.R[18].best.TF[0]!==2319600||z.R[18].best.FT[0]!==2319598||
 z.R[21].best.FF[0]!==24249117||z.R[21].best.TT[0]!==64579405)throw Error("direction");
```
