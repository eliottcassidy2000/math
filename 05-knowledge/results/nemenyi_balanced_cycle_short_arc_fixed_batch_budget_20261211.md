# Fixed short-arc pair batches on a balanced cycle quotient

**Proved in the spent-lie cleanup model.** For k≥3 cyclic candidate positions and one simultaneous batch of pair queries, each pair required to lie in a cyclic arc of at most w edges, the exact minimum number of queries is

    w=1:    k−1,
    w=2:    ceil(2(k−1)/3),
    w≥3:    ceil(k/2).

If one can query any number r≥3 of slots in the same arc of range two, the exact minimum instead is ceil((k−1)/2). This combines the [adaptive local-arc recurrence](nemenyi_balanced_cycle_local_grouped_cleanup_exact_20261211.md) with the [unrestricted batch law](https://app.slack.com/archives/C0CR5PHT4LR/p1797018581639919). Range three already attains the *unrestricted pair batch* cost, even though a single scan still cannot bisect an arbitrarily large cycle.

## Signatures on interfaces

A query with two endpoints tests membership of the repaired interface in one of the two cyclic arcs between them. This is an exact description of the two local orbit outcomes, even for noncommuting labels, by the single-step gauge normalization from the previous note. Taking the complement of a query's bit changes no identifiability, so each query may be marked as a test of an interval of at most w edges. For a batch, the candidate signatures must all be distinct.

At w=1 each query can mark one candidate, and all unmarked candidates have the same signature. Thus k−1 is exact. At w=2 with pair queries, b intervals have at most 2b incidences in total. Among distinct signatures there can be at most one empty signature and at most b singletons. Their total sizes are therefore at least 2k−2−b. This forces `b≥ceil(2(k−1)/3)`. To attain it, leave one candidate unmarked. Partition the others into blocks of three consecutive edges and one leftover block of size zero, one or two. Two pair queries on the first two and the last two edges of a triple give its three signatures 10,11,01, using at most two steps of range. On the leftover block use one singleton query per edge. Different blocks use distinct query coordinates. This has exactly the claimed cost.

If w=2 and r≥3, each grouped read has one common outside outcome and covers at most two candidate edges in the other outcomes. At most one candidate can be outside all the chosen local arcs, so k−1≤2b. Conversely a three-vertex query separates the two single-edge gaps from one another and from the outside gap. Use disjoint consecutive two-edge blocks, with one singleton block when needed, and leave the last candidate in the common outside signature.

## The three-step threshold

Any fixed batch of b pairs changes its output only at the at most 2b cyclic cutpoints, so there are at most 2b distinct outcomes. This gives b≥ceil(k/2) at any range.

For even k=2b≥6, use the b length-three intervals starting at cyclic positions 0,2,…,2b−2. Odd edges occur in just one interval and give distinct singleton signatures. Even edges occur in two cyclically neighboring intervals, and those two-element signatures are distinct because b≥3. At k=4, two queries on intervals {0,1} and {1,2} give 00,10,11,01. For odd k=2b−1≥3, take the chain of b length-three intervals starting at 0,2,…,2b−2 in the linear edge list 0,…,2b. Delete its two endpoint edges 0 and 2b and regard the retained edges as a cycle; the first and last queries shorten to length two. Singletons at the odd edges and neighboring pairs at the internal even edges give all 2b−1 distinct signatures. These constructions achieve the cutpoint lower bound at range three.

The distinction from adaptive cleanup is substantive: a range-three fixed pair batch can pack two cutpoints per report all around the circle, although an adaptive local report has only a bounded amount of span to remove from its worst branch.

## Replay

Compare the formulas to exact finite separating-set search in 51 models through k=11. A query corresponds to the set of candidate pairs whose signatures it separates. The replay finds a cover with the claimed budget and rules out one fewer; 6,194 memoized states are visited.

```js
let tests=0,nodes=0;
for(let k=3;k<=11;k++)for(let r=2;r<=3;r++)for(let w=1;w<=Math.min(k-1,4);w++){
 if(r===3&&w>2)continue;
 let pair=[];
 for(let x=0;x<k;x++)for(let y=x+1;y<k;y++)pair.push([x,y]);
 const Q=[];
 for(let m=1;m<(1<<k);m++){
  const V=Array.from({length:k},(_,i)=>i).filter(i=>m>>i&1);if(V.length<2||V.length>r)continue;
  const G=V.map((v,j)=>(V[(j+1)%V.length]-v+k)%k);
  if(k-Math.max(...G)>w)continue;
  let g=Array(k).fill(-1);
  for(let j=0;j<V.length;j++)for(let s=0;s<G[j];s++)g[(V[j]+s)%k]=j;
  let p=0n;pair.forEach(([x,y],i)=>{if(g[x]!==g[y])p|=1n<<BigInt(i)});
  Q.push(p);
 }
 const ALL=(1n<<BigInt(pair.length))-1n,memo=new Map();
 function f(S,d){
  if(!S)return true;if(!d)return false;const key=S.toString(16)+":"+d;
  if(memo.has(key))return memo.get(key);
  let opts=null;
  for(let i=0;i<pair.length;i++)if((S>>BigInt(i))&1n){
   const t=Q.filter(q=>(q>>BigInt(i))&1n);if(!opts||t.length<opts.length)opts=t;
  }
  const z=opts.some(q=>f(S&~q,d-1));memo.set(key,z);return z;
 }
 const b=w===1?k-1:w===2&&r===2?Math.ceil(2*(k-1)/3):w===2?Math.ceil((k-1)/2):Math.ceil(k/2);
 if(!f(ALL,b)||f(ALL,b-1))throw Error([k,r,w,b]);
 tests++;nodes+=memo.size;
}
console.log({tests,nodes});
```
