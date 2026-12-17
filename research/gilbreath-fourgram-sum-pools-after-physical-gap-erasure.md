# Physical gap erasure: exact sum-pool budgets at width thirteen

Use the pinned four-gram wheel model, five hidden gaps 5–9 and unweighted sums over named subsets. Erase one physical gap, flag its address, and lose **all** pools that touch it. The surviving reports can then have independent errors or erasures. Complementary subsets are distinct physical pools here: they report equivalent information when both are intact but survive different physical erasures. A physical pool is never repeated. The full five-gap pool is constant and always lost in this model.

With arbitrary pools the exact minimum installed sizes for surviving distance 1 through 8 are **2, 4, 8, 10, 14, 16, 22, 28**, with respectively **3, 1, 424, 30, 204, 1, 27, 1** optimal banks. Thus one physical erasure alone takes 2 pools, one physical erasure and one wrong surviving report takes 8, and adding an erased report takes 10. With interval-only pools, distance 1 takes exactly 2 pools and every higher distance is impossible. The unique interval bank is `{5,6,7,8}` and `{9}`.

The [prior integer-sum theorem](https://github.com/eliottcassidy2000/math/blob/bd62b6cb599ffba088b822c8b9a00aba75874f6f/research/gilbreath-width-thirteen-optimal-pooled-gap-read-fault-law.md) shows that every depth-changing pair separates every pool of at least one of the three swap families: pools containing exactly one of i and 9, for i=5,7,8. This remains true on restricting to surviving pools, because it is pointwise containment of distinguishing sets. Conversely, the three actual swap witnesses distinguish exactly their own families, and the physical erasure can land anywhere. So the worst surviving distance is precisely the minimum over the **15 named combinations** (erased gap, swap family) of the count of chosen pools that avoid the erased gap and meet the swap in exactly one position. This uses only 15 constraints rather than the [26 XOR constraints](https://github.com/eliottcassidy2000/abstract-structures/blob/5cf1bc823ac581f63477aefd8b1759bef221b85c/research/gilbreath-fourgram-xor-banks-after-a-physical-gap-erasure.md), and it accounts for the smaller integer-sum budgets.

One sharp eight-pool bank uses masks `5,9,12,13,18,19,22,26`, low bit for gap 5. The interval impossibility already follows from erasing gap 8 in the swap of gaps 8 and 9: only the singleton {9} can separate them among surviving interval pools. With the record fixing the total, each surviving exact sum can instead report one record-chosen threshold bit; that does not change the distance because an ambiguous record has exactly two candidates.

The solver is adapted from the XOR complement search: maximize omitted physical pools under a separate capacity for each of the 15 constraints. Once a constraint saturates, every remaining member must be installed. The pruning bound partitions the available omission positions into disjoint pieces of constraints and adds their capacity deficits. Thus the strict pruning inequality cannot discard equally optimal banks. This is a wheel-model read bound, not a prime-window realization.

## Exact replay

```js


const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function solveComp(I,caps,univ){
 let best=-1,count=0,sample=0, nodes=0;
 let R=Array.from({length:31},(_,i)=>I.map((m,j)=>(m>>i&1)?j:-1).filter(j=>j>=0));
 const capacity=caps.slice();
 function go(avail,k,M){
  nodes++;
  if(!avail){if(k>best){best=k;count=0;sample=M;}if(k===best)count++;return;}
  if(k+pc(avail)<best)return;
  let B=avail, lim=0;
  // A disjoint partition of available bits into pieces of constraints bounds the additional size.
  while(B){let s=0,l=0;
   for(let j=0;j<I.length;j++){const U=B&I[j],t=pc(U)-capacity[j];if(t>l){l=t;s=U;}}
   if(l===0)break;lim+=l;B&=~s;
  }
  if(k+pc(avail)-lim<best)return;
  let bit=0,score=-1;
  for(let U=avail;U;U&=U-1){let b=U&-U,i=31-Math.clz32(b),u=R[i].reduce((s,j)=>s+20/capacity[j],0);if(u>score){score=u;bit=b;}}
  avail&=~bit;
  const i=31-Math.clz32(bit);let A=avail;
  for(const j of R[i])if(!--capacity[j])A&=~I[j];
  go(A,k+1,M|bit);
  for(const j of R[i])capacity[j]++;
  go(avail,k,M);
 }
 let A=univ;for(let j=0;j<I.length;j++)if(!caps[j])A&=~I[j];go(A,0,0);return [best,count,sample,nodes];
}

function model(contiguous){
const U=Array.from({length:31},(_,i)=>i+1).filter(p=>p!==31&&(!contiguous||[1,3,7,15].some(q=>[0,1,2,3,4].some(j=>(q<<j)===p))));
const C=[];
for(const t of [0,2,3])for(let e=0;e<5;e++){let c=0;
 for(const p of U)if(!(p&(1<<e))&&Boolean(p&(1<<t))!==Boolean(p&16))c|=1<<(p-1);
 C.push(c);}
const I=[...new Set(C)],univ=U.reduce((m,p)=>m|1<<(p-1),0),out=[];
for(let d=1;d<=Math.min(...I.map(pc));d++){
 const [omit,count,M,nodes]=solveComp(I,I.map(w=>pc(w)-d),univ),B=univ^M; if(I.some(w=>pc(w&B)<d))throw Error("distance");
 out.push([d,U.length-omit,count,U.filter(p=>B&(1<<(p-1))),nodes]);
}
return [I.length,I.map(pc),out];
}
return [model(false),model(true)];
```
