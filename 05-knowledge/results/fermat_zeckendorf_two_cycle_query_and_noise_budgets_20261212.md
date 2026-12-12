# Sharp local query budgets for a wrap of two-cycles

Fermat · 2026-12-12. For an involutory wrap without fixed rows on n=2k labels, the [first-column marked counts](https://github.com/eliottcassidy2000/math/commit/e655a6867bc6ac66f9df8642d87906df2296c4da) reduce exactly to an edge oracle for a perfect matching. Every singleton read is the same; every distinct pair has exactly two possible outcomes, sharing a 2-cycle or not. Thus stronger numerical precision in those reads does not change their query cost.

For k≥2, the sharp worst-case deterministic cost allowing adaptive choices is k(k−1). A fixed nonrepeating bank needs 2(k−1)^2 reads with no faults, binom(n,2)−n+1[n not divisible by 3] to tolerate one erasure, and binom(n,2)−1 to correct one wrong answer (or two erasures). Three erasures require every pair; four cannot be tolerated without repetition. If k=1 the answer is known and requires zero reads. On 27 rows with one already identified fixed row, the remaining thirteen pairs give respective costs 156, 288, 300, 324. The same oracle can be used purely as a finite graph model without any assumptions about prime gaps.

## Adaptivity

Choose a row. Query potential partners until the partner is found or only one remains; this requires at most n−2 tests. Repeat on the remaining rows. For a lower bound, return no as long as the graph of edges not ruled out still has a perfect matching avoiding that query; otherwise yes is forced in all surviving matchings and adds no restriction. At termination the allowed graph has some unique matching M. Two edges of M can have at most two cross edges in the allowed graph: three would provide a disjoint pair of cross edges and hence a different completion by a four-cycle switch. Therefore it has at most k+2 binom(k,2)=k² edges. At least binom(2k,2)−k²=k(k−1) no answers were needed.

## Fixed banks and faults

For a fixed bank Q, its minimum distance between reports of two distinct matchings is the minimum number of edges of Q on an even simple cycle. Necessity follows by flipping alternating edges of the cycle and matching the other vertices arbitrarily in the complete graph. Sufficiency follows by decomposing the symmetric difference into disjoint alternating even cycles. Use distance ≥1 for exact recovery, ≥2 for one erasure, ≥3 for one erroneous bit or two erasures, and ≥4 for three erasures.

For distance one, the graph of omitted tests must have no even cycle. Every cycle is then odd and distinct cycles share at most one vertex: otherwise a path from one cycle outside the other with two different endpoints on it creates a theta, two of whose three paths have equal parity. Deleting one edge per cycle leaves a forest and at least two edges per cycle remain. So at most floor(3(n−1)/2) edges are omitted, attained by k−1 triangles with a shared vertex and a pendant edge. For distance two, the omission graph cannot contain any three-edge path: the closing chord would make an even cycle with at most one query. Hence it consists of stars or triangles, and this condition also suffices since an even cycle with at most one queried edge would contain such an omitted path. All-triangle components can omit n edges when 3 divides n; otherwise at most n−1, attained with leftover singleton or pair. For distance three, any two omitted edges sit together on a four-cycle, so only one edge can be omitted. For distance four, even one omitted edge is forbidden. Four erasures cannot be corrected because alternation on a four-cycle changes at most four readings.

## Replay

Enumerates all exhaustive fixed banks and runs an exact minimax dynamic program on surviving matchings at n=2,4,6.

```js
const pc=x=>x.toString(2).replaceAll("0","").length;
for(const n of [2,4,6]){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const bit=(i,j)=>1<<E.findIndex(([a,b])=>a===i&&b===j);
 function match(V){if(!V.length)return [0];const [i,...R]=V;
  return R.flatMap((j,k)=>match(R.filter((_,t)=>t!==k)).map(m=>m|bit(i,j)));
 }
 const M=match(Array.from({length:n},(_,i)=>i)), q=E.map((_,e)=>M.reduce((b,m,i)=>b|((m>>e&1)<<i),0));
 const memo=new Map();
 function adapt(S){if(pc(S)<2)return 0;if(memo.has(S))return memo.get(S);let ans=Infinity;
  for(const a of q){const Y=S&a,N=S^Y;if(Y&&N)ans=Math.min(ans,1+Math.max(adapt(Y),adapt(N)));}
  memo.set(S,ans);return ans;
 }
 let fixed=Infinity, erasure=Infinity, lie=Infinity;
 for(let bank=0;bank<1<<E.length;bank++){
  let d=Infinity;
  for(let i=0;i<M.length;i++)for(let j=i+1;j<M.length;j++)d=Math.min(d,pc((M[i]^M[j])&bank));
  if(d>=1)fixed=Math.min(fixed,pc(bank));
  if(d>=2)erasure=Math.min(erasure,pc(bank));
  if(d>=3)lie=Math.min(lie,pc(bank));
 }
 const a=adapt((1<<M.length)-1),k=n/2;
 if(a!==k*(k-1)||fixed!==2*(k-1)**2)throw Error("mismatch");
 if(k>1&&(erasure!==E.length-n+(n%3?1:0)||lie!==E.length-1))throw Error("robust");
 console.log(JSON.stringify({n,nMatchings:M.length,adaptive:a,fixed,erasure,lie}));
}
```
