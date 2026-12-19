# The six-column Rule 30 alternating-center gap language

The [four-site strip](https://github.com/eliottcassidy2000/math/blob/883a34d0b0c341ddf6b81e1532df849a51c6b424/research/rule30-period-two-four-column-mask-gap-bound.md) admits every marked gap word over 1,2,3,4, where a gap counts zeros between consecutive retained ones. Enforce updates at sites 1–6 instead, with site 7 still free. The complete finite gap language after a first mark is now recognized by the following eight-state deterministic table. Start at state 0; every numbered state accepts, and a dash rejects.

| State | Gap 1 | Gap 2 | Gap 3 | Gap 4 |
|---|---:|---:|---:|---:|
| 0 | 1 | 2 | 2 | 2 |
| 1 | 3 | – | 2 | 2 |
| 2 | 3 | 4 | 2 | 2 |
| 3 | 5 | – | 6 | 2 |
| 4 | – | 4 | – | 7 |
| 5 | 5 | – | 6 | – |
| 6 | 3 | – | 2 | 2 |
| 7 | – | 4 | – | 2 |

In particular the two-gap word **12 is impossible**, but 111… and 444… both remain feasible for the free-boundary six-column strip. Existing density bounds therefore remain sharp for this strip. In the number of gaps rather than clock time, the exponential growth rate drops from 4 at width four to **exactly 3** at width six. Initial counts for lengths 0–6 are 1,4,15,50,152,458,1377.

## Exact replay and growth proof

At alternating center inputs 0,1 take the four two-tick successors with free incoming bits at the outer boundary. For each marked gap apply the specified number of zero samples and then one sample of value one. Enumerate the resulting subsets from the initial subset after a first mark. The exact replay below proves closure. Thus a path exists for every accepted finite word. The same holds for infinite accepted gap sequences by finite branching and compactness.

For the count take the nonnegative adjacency matrix with one contribution per legal letter, even when two letters have the same target. The strictly positive vector (295,210,225,180,45,105,210,90) is multiplied by exactly 3. Bounding the all-ones vector above and below by constant multiples of this vector proves the exact exponential rate without needing irreducibility.

~~~js
const w=6, F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&63;
const G=Array.from({length:64},(_,s)=>[0,1,2,3].map(k=>F(F(s,0,k&1),1,k>>1)));
const step=(S,b)=>[...new Set(S.filter(s=>(s&1)===b).flatMap(s=>G[s]))].sort((a,b)=>a-b);
const U=step(Array.from({length:64},(_,i)=>i),1), Q=[U], seen=new Map([[U.join(),0]]);
const E=[];
for(let i=0;i<Q.length;i++){
 let S=Q[i];E[i]=[];
 for(let gap=1;gap<=4;gap++){
  S=step(S,0);const R=step(S,1), key=R.join();
  if(!R.length){E[i].push(-1);continue;}
  if(!seen.has(key)){seen.set(key,Q.length);Q.push(R);}
  E[i].push(seen.get(key));
 }
}
const want=[[1,2,2,2],[3,-1,2,2],[3,4,2,2],[5,-1,6,2],[-1,4,-1,7],[5,-1,6,-1],[3,-1,2,2],[-1,4,-1,2]];
if(JSON.stringify(E)!==JSON.stringify(want))throw Error("state graph");
const v=[295,210,225,180,45,105,210,90];
if(E.some((R,i)=>R.reduce((s,j)=>s+(j<0?0:v[j]),0)!==3*v[i]))throw Error("growth");
~~~

This is a conditional restriction on an eventually alternating actual center, not a proof that it alternates or cannot alternate. The free seventh site still does not enforce the true nonlinear exterior.