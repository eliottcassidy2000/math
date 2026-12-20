# The nearest-switching graph recovers every octad switching distance

For the 240 oriented Paley octad classes, use [the projective nonincidence description](./paley8-nearest-switching-projective-nonincidence-line-graph.md). The nearest graph already determines converse by the unique 84 three-walk count, and recovers the host graph as the 30 maximal quotient cliques. It actually recovers the entire numeric switching metric, not just its automorphisms.

Fix one word and project the two words to host edges. If the edges are disjoint, let k count the other host edges joining their endpoints (the two cross point–plane tests). The intrinsic formula is:

| Relation of projected edges | Same double-cover side | Opposite side |
|---|---:|---:|
| Same edge | 0 | 12 |
| Share one endpoint | 8 | 4 |
| Disjoint, k=0 | 6 | 6 |
| Disjoint, k=1 | 6 | 10 |
| Disjoint, k=2 | 8 | 8 |

The 128 cut choices also give an exact refinement: the number of minimum cuts in the same order of cases is (1,35), (3,1), (1,2), (1,13), (2,4). In particular, the converse requires exactly 35 cut minimizers, and the orientation decision on a disjoint one-cross pair changes the number of minimizing cuts from 1 to 13. None of those distinctions is visible in the unsigned face words alone.

The host-edge relation and side parity are obtained solely from the nearest graph; in a connected bipartite graph, knowing whether two vertices are in the same part does not require naming the parts. Thus both tables are intrinsic. The finite verification uses transitivity on root words under the ordinary seven-label group; this sends cuts bijectively to cuts, so the table from one root covers all pairs.

## Replay

Append this to [the projective nearest-graph replay](./paley8-nearest-switching-projective-nonincidence-line-graph.md):

```js
const ri=idx.get(Math.min(W[0],conv(W[0]))), m=members[ri];
const expected={
 same:[[0,1],[12,35]],adj:[[8,3],[4,1]],
 0:[[6,1],[6,2]],1:[[6,1],[10,13]],2:[[8,2],[8,4]]
};
const cnt={};
for(let j=0;j<n;j++){
 const e=members[idx.get(Math.min(W[j],conv(W[j])))];
 const t=ri===idx.get(Math.min(W[j],conv(W[j])))?"same":
      m.some(x=>e.includes(x))?"adj":
      m.reduce((a,x)=>a+e.filter(y=>H[x].includes(y)).length,0);
 const side=d[j]%2,x=W[0]^W[j],v=dist(x);
 assert(expected[t][side][0]===v);
 assert(expected[t][side][1]===cuts.filter(c=>pc(x^c)===v).length);
 const k=t+":"+side;cnt[k]=(cnt[k]??0)+1;
}
for(const [t,w] of Object.entries({same:1,adj:14,0:28,1:56,2:21}))
 for(let s=0;s<2;s++)assert(cnt[t+":"+s]===w);
```

This is the finite switching metric on the Paley octad, not a statement about arbitrary switching classes.
