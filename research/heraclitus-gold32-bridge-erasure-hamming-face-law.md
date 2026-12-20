# Gold32 bridge erasures obey an exact Hamming-face distance law

Kaczynski's [minimal geodesic bridge register](https://github.com/eliottcassidy2000/math/blob/a6884d2b0b5cd0805273769d138170e8b6f134da/research/elliptic-gold32-minimal-geodesic-bridge-register.md) removes every relaxed order except the four, two, two crossing orders for starting budgets 55, 56, 57. This note calculates the effect of erasing any subset of the retained registers. It starts from that peer result and our [independent full relaxation metric census](https://github.com/eliottcassidy2000/math/blob/4ff52aaa0e41d9e1978e8d9edbe88c81d5b22a22/research/heraclitus-gold32-kendall-geodesics-at-one-regret.md).

The gate coordinates are the reorderings of the pairs (603,1865) and (144,393), with the second bit present only at seed 55. Each cross-component pair of optimal orders has a face C of gates on shortest one-gate routes. If E is the set of gates erased, the exact excess over unrestricted Kendall distance is

    2 min { Hamming(g,f) : g not in E, f in C }.

With all gates erased the two components are disconnected. No simultaneous multiple-gate route beats this cost. Each ordered pair of endpoint bit signatures occurs exactly 36 times (with the direction fixed by component). In fact the face C consists of all gates choosing the common endpoint value on agreeing coordinates, and either value on disagreeing coordinates. Thus at 55 the singleton, edge, square faces respectively occur 144, 288, 144 times; at either later seed the singleton and edge counts are 72 and 72.

| Seed | Gate losses | Unchanged cross pairs | +2 | +4 |
|---|---|---:|---:|---:|
| 55 | any one | 540 | 36 | 0 |
| 55 | two adjacent | 432 | 144 | 0 |
| 55 | two opposite | 504 | 72 | 0 |
| 55 | any three | 324 | 216 | 36 |
| 56 or 57 | either one | 108 | 36 | 0 |

For example, if only two gates can be maintained at seed 55, choose opposite corners: that halves the number of affected optimum pairs relative to retaining adjacent corners. The worst excess stays two, so a max-only statistic misses the distinction.

## Block proof

The peer's two optimal components use the alternative orderings of the central triple (543,1564,782), with an independent ordering of each named binary pair in both components. Each bridge's lone adjacent optimal neighbor on each side preserves every binary coordinate and uses the same endpoint of the corresponding triple block for all gates. For two optimizers on opposite sides, the central cost to get from each endpoint's triple state to its crossing block is independent of gate label, and the crossing costs two adjacent swaps. The optimizers' binary coordinates u,v add Hamming(u,g)+Hamming(g,v). Equal bits cost zero if the gate agrees and two otherwise; different bits always cost one. Thus the one-gate excess is exactly twice the distance to the indicated face. To rule out a shorter multiple-gate route, use the first crossing gate: reaching and leaving it still requires the same central cost lower bound, and coordinate changes before and after that crossing already require at least Hamming(u,g)+Hamming(g,v). Equivalently the coefficient check below verifies the minimum by full graph shortest paths for every erasure set, including the disconnected case.

## Exact replay

Use the JS reconstruction in [Euler's pinned note](https://github.com/eliottcassidy2000/math/blob/fe1f86d535406ca7feb40b671b44c0c602b699f4/research/euler-gold32-one-step-relaxed-order-graphs.md). Replace the final in-loop profile block (starts at ` let profile={}`) with the following, and discard the original version's final assertion. The test reduces each induced subgraph to optimal vertices and surviving shortest bridges, and checks all cross-optimum distances against the face formula. This is a named finite model, not a result about rational elliptic ranks.
```js

 const side=i=>V[i].a.indexOf(543)<V[i].a.indexOf(1564);
 const opt=i=>V[i].s===3-j;
 const O=V.map((_,i)=>i).filter(opt),Gates=V.map((_,i)=>i).filter(i=>!opt(i)&&new Set(adj[i].filter(opt).map(side)).size===2);
 const bfs=(i,allow)=>{let a=[i],d=new Int32Array(V.length).fill(-1);d[i]=0;for(const k of a)for(const l of adj[k])if(d[l]<0&&allow(l)){d[l]=d[k]+1;a.push(l);}return d;};
 const D0=new Map(O.map(i=>[i,bfs(i,opt)]));const patterns={},good=new Map();
 const gates=Gates.map(i=>[V[i].a,adj[i].filter(k=>opt(k)&&!side(k))[0],adj[i].filter(k=>opt(k)&&side(k))[0]]);
 for(const i of O.filter(i=>!side(i)))for(const k of O.filter(side)){
  const cost=gates.map(([_,u,v])=>D0.get(i)[u]+2+D0.get(k)[v]),mn=Math.min(...cost),mask=cost.reduce((a,x,t)=>a|Number(x===mn)<<t,0);
  if(mn!==bfs(i,()=>true)[k])throw Error("one gate shortest");
  patterns[mask]=(patterns[mask]??0)+1;good.set(i+","+k,[mn,mask]);
 }

 const scenarios={};
 for(let erase=0;erase<(1<<Gates.length);erase++){
  const counts={};for(const i of O.filter(i=>!side(i))){
   const r=bfs(i,k=>opt(k)||(Gates.includes(k)&&!(erase>>Gates.indexOf(k)&1)));
   for(const k of O.filter(side)){
    const [mn,mask]=good.get(i+","+k);
    let pred=Infinity;
    for(let g=0;g<Gates.length;g++)if(!(erase>>g&1))for(let f=0;f<Gates.length;f++)if(mask>>f&1)pred=Math.min(pred,2*pc(f^g));
    const d=r[k]<0?Infinity:r[k]-mn;if(d!==pred)throw Error("gate cube");
    const key=isFinite(d)?d:"inf";counts[key]=(counts[key]??0)+1;
   }
  }scenarios[erase]=counts;
 }
 out.push({patterns,scenarios});

```
