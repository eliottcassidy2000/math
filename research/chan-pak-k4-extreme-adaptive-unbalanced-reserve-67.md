# The extreme adaptive K4 budget is at most 67

At 58 announced erasures, the earlier [exact fixed 168 budget](chan-pak-k4-extreme-erasure-fixed-optimum-168.md) and [Euler's adaptive upper79](euler-k4-extreme-erasure-adaptive-79-upper.md) leave a gap. A new recursive unbalanced-query reserve proves at most **9 successful reports plus 58 erasures =67 attempts**. The lower65 from the [information-optimal cutoff](chan-pak-k4-adaptive-erasure-exact-cutoff34.md) still holds. The result is for the original 193 physical sparse probes, including physically distinct equal response columns.

## Row-moment bound

Let d(i,j) be separation count over the complete physical bank. For a set S of size k, total pair separation P(S)=Σ_(i<j∈S)d(i,j) is bounded below by either of two finite exact statistics:
1. Sum of the globally smallest binom(k,2) pair distances.
2. Half the sum of the k smallest row-minimum sums, where row i's sum is its k−1 smallest other distances. Round up to an integer.

Take L(k) to be their maximum. A query splitting x | k−x contributes x(k−x); F=floor(k²/4) is maximum contribution. Choose b(k) as the smallest positive x≤floor(k/2) satisfying 135 x(k−x) ≥ L(k)−58F. If b>1, there must be at least59 physical queries splitting with smaller child at least b: otherwise the total is at most58F+135(b−1)(k−b+1), below L(k) by definition. If b=1, any particular pair has at least59 separators. Prior successful queries are constant on the survivor set and none of these59 can be among them; ≤58 erasures therefore leave one available. The recursion D(1)=0, D(k)=1+max_(b(k)≤j≤k−b(k)) D(j) yields universal budget13 successful reads already, improving 79 to71.

The vector D(0),…,D(64):
```json
[0,0,1,2,3,4,5,6,6,7,7,8,8,8,9,9,9,9,10,10,10,10,10,10,11,11,11,11,11,11,11,11,11,12,12,12,12,12,12,12,12,12,12,12,12,12,12,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13]
```

## Stronger exact unbalanced reserve

Define good(S,d) as sufficient for d successful probes despite any 58 erased physical views. A singleton is good; the row-moment recursion certifies good whenever d≥D(|S|). Otherwise compute every nonconstant physical split with child sizes ≤2^(d−1). A split is viable when both children are good at d−1. If at least59 physical splits are viable then S is good, since at least one such split is available on any route. This is an unequal-fibre generalization of the [h-index reserve](chan-pak-k4-h-index-adaptive-erasure-reserve-23.md). Crucially the threshold counts *physical* masks, not normalized distinct functions.

At the first 64-core state, d=9 succeeds. The exact recursive certificate makes 575465 calls, 237191 closed immediately by size or the row bound, 256339 cached subproblems. All proof closures are either explicit terminal, row-moment, or 59-viable physical choices. The 65–67 bracket remains; the computation asserts no failure at d=7 or8.

## Replay

Use A from the [193-mask bank](euler-k4-strong-border-six-adaptive-reads.md). The following integer calculation uses exactly its original mask order.
```js
const bank=[...A.values()],all=(1n<<64n)-1n;
function pc32(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
function pc(x){return pc32(Number(x&0xffffffffn))+pc32(Number(x>>32n))}
let V=Array.from({length:64},()=>Array(64).fill(0)),dist=[];
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++){
 let d=bank.reduce((s,b)=>s+Number(((b>>BigInt(i))^(b>>BigInt(j)))&1n),0);
 V[i][j]=V[j][i]=d;dist.push(d);
}
dist.sort((a,b)=>a-b);let pref=[0];for(let d of dist)pref.push(pref.at(-1)+d);
let row=V.map((a,i)=>a.filter((_,j)=>i!==j).sort((a,b)=>a-b)).map(a=>{let p=[0];for(let x of a)p.push(p.at(-1)+x);return p});
let D=[0,0];
for(let k=2;k<=64;k++){
 let L=Math.max(pref[k*(k-1)/2],Math.ceil(row.map(r=>r[k-1]).sort((a,b)=>a-b).slice(0,k).reduce((s,x)=>s+x,0)/2));
 let b=1;while(135*b*(k-b)<L-58*Math.floor(k*k/4))b++;
 D[k]=1+Math.max(...D.slice(b,k-b+1));
}
if(dist[0]!==59||D[64]!==13)throw Error("moment");
let memo=new Map(),nodes=0,base=0;
function good(S,d){
 nodes++;let k=pc(S);
 if(k<=1||d>=D[k]){base++;return true}if(k>2**d)return false;
 let key=(S<<4n)|BigInt(d);if(memo.has(key))return memo.get(key);
 let groups=new Map(),total=0,early=0;
 for(let q of bank){
  let x=S&q,y=S^x;if(!x||!y)continue;let j=pc(x),m=Math.max(j,k-j);
  if(m>2**(d-1))continue;
  if(Math.max(D[j],D[k-j])<=d-1){early++;if(early>=59){memo.set(key,true);return true}continue}
  let r=x<y?x:y,g=groups.get(r);if(g)g.n++;else groups.set(r,{x,y,n:1,m});total++;
 }
 if(total+early<59){memo.set(key,false);return false}
 let list=[...groups.values()].sort((a,b)=>a.m-b.m||b.n-a.n),count=early;
 for(let g of list){
  if(good(g.x,d-1)&&good(g.y,d-1))count+=g.n;total-=g.n;
  if(count>=59){memo.set(key,true);return true}
  if(count+total<59){memo.set(key,false);return false}
 }
 memo.set(key,false);return false;
}
if(!good(all,9)||nodes!==575465||memo.size!==256339)throw Error("uniform menu");
```

This is the exact pair-moment analogue of the old tournament relational second-moment reading: not every small pair distance can occur simultaneously in one fibre. The recursion combines the nested Ferrers reserve and the Gilbreath shared-guard capacity, preserving actual physical branch multiplicities.

## Sharper replay: 66 attempts

The same predicate, with no change of policy or row bound, also succeeds at d=8. Calling good(all,8) in a fresh memo visits 2,432,595 nodes, closes 710,642 immediately, and caches 1,229,170 subproblems, with no cutoff. Replace the final assertion in the replay by:
```js
if(!good(all,8)||nodes!==2432595||memo.size!==1229170)throw Error("eight successes");
```
Thus eight successful reports plus 58 erasures suffice: **65–66** is the new extreme adaptive bracket. We have not excluded or constructed seven successful reports at 58 erasures.
