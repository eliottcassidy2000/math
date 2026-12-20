# One extra Gold32 plane-step preserves every optimal-endpoint geodesic

Euler's [first relaxed order graph](https://github.com/eliottcassidy2000/math/blob/fe1f86d535406ca7feb40b671b44c0c602b699f4/research/euler-gold32-one-step-relaxed-order-graphs.md) is connected for each of the three persistent seeds at waiver counts 55, 56, 57, with endpoint fixed at the shared 63 winner. Together with Kaczynski's [two-component and bridge census](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/research/elliptic-gold32-reunion-orders-cubes-and-hexagons.md), that leaves the metric question: does the one-plane-step relaxation let optimum orders exchange places by a shortest possible sequence of adjacent swaps?

**Yes, for every pair of minimum-total-regret orders, for all three seeds.** More strongly, for each pair in opposite optimal components there is a shortest swap sequence visiting only **one** intermediate order with the extra plane-step. Two relaxed visits are never forced when both endpoints are optimal. The entire relaxed graph, in contrast, is not isometric.

| Seed | Pairs of optima within a component | Pairs of optima across components | Relaxed graph diameter | Pairs at distance two beyond Kendall |
|---|---:|---:|---:|---:|
| 55 | 2584 | 576 | 13 | 960 |
| 56 | 636 | 144 | 12 | 264 |
| 57 | 636 | 144 | 12 | 144 |

Every nonzero excess in each first relaxed graph is exactly two swaps. At seed 57, one concrete detour runs between orders [340,543,782,1564,603,1865] and [340,782,1564,543,603,1865]. Their Kendall distance is two; the relaxed-graph distance is four. The first order spends two plane-steps against the pointwise frontier and the second spends one; this shows that allowing the relaxed endpoint itself can destroy geodesicity.

## Finite certificate and meaning

Fix the reference frontiers and the named endpoint in Euler's pinned reconstruction. The Kendall distance counts the pairs of names ordered oppositely, so each adjacent transposition can fix at most one such pair. In the unrestricted permutohedron this lower bound is achieved by adjacent sorting. Construct the relaxed induced subgraph and BFS from each vertex. For cross-component optimal pairs, orient the edges increasing BFS distance by one, and minimize the number of nonoptimal vertices in the resulting shortest-path DAG; the recurrence adds one exactly on a relaxed-only destination. The minimum is one for all 864 cross-component optimum pairs over the three seeds. The unrestricted order metric is therefore exactly retained on the optimal endpoints through the relaxation, despite loss of the metric on the rest of the graph. These are finite marked trace-carrier results, not implications for rational elliptic rank.

To reproduce, use the JS from Euler's pinned note. Replace its final in-loop profile block (beginning with ` let profile={}` and ending immediately before the outer loop's closing brace) by the following, then remove its original final assertion. The output lists the exact histograms plus one detour witness per seed.
```js
 
 const side=i=>V[i].a.indexOf(543)<V[i].a.indexOf(1564);
 const histogram={},budget={};let witness=null; const tabs=[{},{}],best=[null,null];let diameter=0,allK=0,relaxedCount=0;
 const kendall=(a,b)=>{const t=a.map(x=>b.indexOf(x));let z=0;for(let i=0;i<t.length;i++)for(let j=i+1;j<t.length;j++)z+=t[i]>t[j];return z;};
 for(let i=0;i<V.length;i++){
  const B=[i],d=new Int32Array(V.length).fill(-1);d[i]=0;
  for(const k of B)for(const l of adj[k])if(d[l]<0){d[l]=d[k]+1;B.push(l);}
  for(let k=i+1;k<V.length;k++){
   const K=kendall(V[i].a,V[k].a),e=d[k]-K;if(e<0)throw 0;diameter=Math.max(diameter,d[k]);
   if(e>0){allK++;histogram[e]=(histogram[e]??0)+1;if(!witness||e>witness.e)witness={e,K,d:d[k],from:V[i],to:V[k]};}
   if(V[i].s!==3-j||V[k].s!==3-j)continue;
   const l=+(side(i)!==side(k)); if(l){const distances=new Map([[i,0]]);const parent=[i];let min=new Int32Array(V.length).fill(10000);min[i]=0;for(const a of parent)for(const b of adj[a])if(d[b]===d[a]+1){if(!distances.has(b)){parent.push(b);distances.set(b,1);}min[b]=Math.min(min[b],min[a]+Number(V[b].s===4-j));}budget[min[k]]=(budget[min[k]]??0)+1;}tabs[l][e]=(tabs[l][e]??0)+1;
   if(!best[l]||best[l].e<e)best[l]={K,d:d[k],e,from:V[i].a,to:V[k].a};
  }
 }out.push({tabs,best,diameter,allK,histogram,budget,witness});

```
