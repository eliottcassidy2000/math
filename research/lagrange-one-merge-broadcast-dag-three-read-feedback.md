# One positive merge already buys feedback in a broadcast DAG

[The tree substitution theorem](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) rules out a gap at three reads. [Hardy's uniform board](https://github.com/eliottcassidy2000/math/blob/f378832393f88023a9f5d40cff2873dcbd28d9d4/research/hardy-three-read-feedback-pairwise-shadow.md) and [Weil's star-marginal match](https://github.com/eliottcassidy2000/math/blob/98b2aeffdcafc131fe878711bbdc7446e9895622/research/weil-three-read-feedback-hidden-from-star-marginals.md) show abstract counterexamples. A single merge vertex with independent local randomness is enough, even with strictly positive, globally sign-symmetric channels and observations restricted to genuine sinks.

Let R be fair. Conditional on R, independently generate three signs U,V,W by binary symmetric channels with correlations 1/8,1/8,3/8. Observed X,Y are independent noisy copies of U,V with correlation 15/16. The remaining sink Z has parents R,U,V. Use a fresh independent draw to transmit R into Z with correlation 3/4 on U=V and 1/8 otherwise. The four observed sinks are X,Y,Z,W. The graph has just one vertex of indegree >1 (its indegree is three). Every local probability is strictly between zero and one. Simultaneously negating all signs leaves the joint law invariant.

Read X,Y, then Z if X=Y and W otherwise. Exact Bayes accuracy is 810785/1048576. The four fixed triples, ordered by the omitted slot X,Y,Z,W, score 11885/16384, 11885/16384, 11/16, and 1477/2048. This explicit policy therefore beats the best fixed bank by 50145/1048576, more than 4.78 percentage points. This need not be the globally optimal adaptive policy. The test does not match the leaf-only distribution of a star, and it does not decide whether a single **two-parent** merge suffices.

## Exact replay

For hidden and observed signs r,u,v,x,y,z,w, the joint weight in units of 1/2^27 is

    (8+ru)(8+rv)(16+15ux)(16+15vy)(8+(u=v ? 6 : 1)rz)(8+3rw).

Group the weights by read transcript, sum the r=+ and r=− columns separately, and keep the larger column. Minimal JS replay:

```js
const totals=Array.from({length:5},()=>new Map());
let mass=0;
for(let i=0;i<128;i++){
  const [r,u,v,x,y,z,w]=Array.from({length:7},(_,j)=>1-2*((i>>j)&1));
  const wt=(8+r*u)*(8+r*v)*(16+15*u*x)*(16+15*v*y)*(8+(u===v?6:1)*r*z)*(8+3*r*w);
  const obs=[x,y,z,w], keys=[[x,y,x===y?z:w],...obs.map((_,j)=>obs.filter((_,k)=>k!==j))];
  mass+=wt;
  keys.forEach((k,j)=>{ k=k.join(); const b=totals[j].get(k)??[0,0]; b[+(r===1)]+=wt; totals[j].set(k,b); });
}
const scores=totals.map(t=>[...t.values()].reduce((s,b)=>s+Math.max(...b),0));
if(mass!==134217728 || String(scores)!=="103780480,97361920,97361920,92274688,96796672") throw Error("replay");
```

The selector is now an actual local update, not an externally attached posterior. Compare the [marked tournament model](https://github.com/eliottcassidy2000/math/blob/3ba76f9e42634f5986f9714f33be8d94e7ab600e/research/tournament-three-read-feedback-without-tree-fork-law.md), where the selector is an XOR of named arc orientations; there is no tree-fork substitution justified by that marking alone.
