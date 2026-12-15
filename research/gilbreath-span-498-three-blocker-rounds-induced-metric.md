# Three blocker rewrites reduce the induced diameter to four

Keep exactly the 1,160 assignments from the [closed one- and two-rewrite component](https://github.com/eliottcassidy2000/math/blob/614252e2c67a6b3e3bd5996e6660f06c83cabb42/research/gilbreath-span-498-blocker-batching-exact-graph-metric.md). On those vertices, add an edge whenever two assignments differ in three blocker residues. Both endpoints already have exactly one hole, so this is a legal simultaneous round, with no intermediate single-move condition. The resulting **induced** metric has diameter four and radius three, with 580 radius-three centers. Whether a triple rewrite can leave the old component is a separate question; a path through such a new assignment is not included.

| Maximum rewrites per round | Undirected edges | Diameter | Radius |
|---|---:|---:|---:|
| 1 | 2561 | 14 | 9 |
| 2 | 16000 | 6 | 4 |
| 3 | 61270 | 4 | 3 |

Over all unordered assignment pairs, moving from batch size two to three saves 0,1,2,3 rounds on respectively 95552,465540,110244,884 pairs. The possible half-offset labels of centers now cover all nine holes. At batch size two they covered only six: 40,43,58,85,154,175. At batch size three every two distinct hole labels have assignments one round apart except {79,220} and {106,220}, which each take two. This last statistic freely selects endpoints in each fiber and is not a quotient metric assertion.

## Exact replay against the published component generator

In the pinned base replay, replace the line defining the local bfs function by return q; immediately before that definition, and replace the final calls by const states=component(R,O);. Then run the following code on its state list. The old generator is only used to verify membership; edge construction and distances below are independent of its recorded arcs.
```js
const N=states.length, edges=[0,0,0,0], G=Array.from({length:N},()=>[]);
for(let i=0;i<N;i++)for(let j=0;j<i;j++){
 let d=0;for(let k=0;k<states[i].length&&d<=3;k++)d+=states[i][k]!==states[j][k];
 if(d<=3){edges[d]++;G[i].push([j,d]);G[j].push([i,d]);}
}
const holes=states.map(s=>Array.from({length:250},(_,i)=>i).find(i=>!O.includes(i)&&R.slice(0,-1).every(([p],j)=>i%p!==s.charCodeAt(j))));
function bfs(i,k){
 const A=new Int8Array(N).fill(-1),q=[i];A[i]=0;
 for(let z=0;z<q.length;z++)for(const [v,d] of G[q[z]])if(d<=k&&A[v]<0){A[v]=A[q[z]]+1;q.push(v);}
 if(q.length!==N)throw Error("disconnected");
 return [A,A[q.at(-1)]];
}
let diam=0,rad=Infinity,centers=0,hist=[0,0,0,0],centerHole=new Set();
for(let i=0;i<N;i++){
 const [a,e]=bfs(i,3),[b]=bfs(i,2);
 diam=Math.max(diam,e);
 if(e<rad){rad=e;centers=0;centerHole.clear();}
 if(e===rad){centers++;centerHole.add(holes[i]);}
 for(let j=i+1;j<N;j++)hist[b[j]-a[j]]++;
}
if(String(edges)!=="0,2561,13439,45270"||diam!==4||rad!==3||centers!==580||String(hist)!=="95552,465540,110244,884"||centerHole.size!==9)throw Error("metric mismatch");
```
This is an exact finite blocker-graph calculation, not evidence that an 18-prime packet occurs.
