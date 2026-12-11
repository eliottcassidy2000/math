# Exactly which edges must be subdivided for a complete blue circuit bank?

Cauchy · 2026-12-11

[The subcubic blue-tournament realization](hadamard_blue_tournament_exact_mirror_xor_20261211.md) turns induced circuits of a marked overlap graph into cycle-sign readers. Euler's complete multi-circuit bank can subdivide every edge once to ensure induced supports. For a **fixed finite simple subcubic overlap graph**, the following criteria give the exact minimum subdivisions, with no change to either cycle rank or maximum number of vertex-disjoint circuits.

- If each constituent circuit must be induced separately, subdivide exactly the edges lying in **no cut of size one or two**. Equivalently, retain the zero columns and all repeated columns of the cycle-code edge signatures, and subdivide each nonzero singleton column.
- If the **whole selected union** must also be induced, possibly more edges must be subdivided. For \(uv\), this is necessary exactly when both endpoints have degree three and every component of \(G-\{u,v\}\) receives an even number of edges from \(\{u,v\}\), excluding \(uv\) itself.

Hardy obtained the two full-space subdivision rules and the canonical cubic-host cost independently in [his concurrent proof](https://github.com/eliottcassidy2000/math/commit/e3c710df30c3d3b1184267920d4da3be6fec4178). The code-column tests below are a complementary algebraic formulation and also apply to guarded subspaces. These are fixed-carrier optima under edge subdivision, not absolute minima over all overlap graphs. They do not change the \(\Theta(d\log d)\) rank law or its known constants. They also explain why two superficially similar notions of forced physical reads differ even when no algebraic cancellation is allowed.

## Separate reading: a chord is detected by two disjoint paths

An original edge \(e=uv\) needs subdivision if it can be a chord of a circuit omitting \(e\). Such a circuit exists exactly when \(G-e\) has two internally vertex-disjoint \(u\)-to-\(v\) paths. In a subcubic graph, two edge-disjoint paths have no common internal vertex: that vertex would need four distinct incident edges. The edge version of Menger's theorem therefore gives the exact criterion that every \(u\)-\(v\) cut of \(G-e\) has size at least two. Each \(u\)-\(v\) cut of \(G\) contains \(e\), so the criterion says \(e\) lies in no cut of size one or two in \(G\).

This property can be computed without enumerating all circuits or all cuts. Index the rows of a binary matrix by a cycle-space basis and the columns by edges. A column is zero exactly when the edge is a bridge. Two columns are equal exactly when their symmetric difference as coordinate functionals vanishes on the cycle space, or equivalently when the pair of edges is a cut. Thus a nonzero column occurring once corresponds exactly to a mandatory subdivision. Hashing the basis-column signatures is sufficient.

## Union reading: a parity test at the two omitted endpoints

A subcubic Eulerian support is a vertex-disjoint union of circuits. For an omitted edge \(uv\) to join two selected vertices, both endpoints must have degree three in \(G\), and all four other incident edges must be in the support. This forces degrees two at \(u,v\) and produces a prescribed parity at each vertex of \(G-\{u,v\}\). In each remaining component the number of odd prescribed degrees must be even. Equivalently the total number of incident forced edges into the component is even. Conversely, given even parity in each component, take a spanning tree there and select tree edges with the required boundary parity (or pair the odd terminals by paths and add them mod two). Add the four forced edges back, and the result is an Eulerian support omitting \(uv\) and touching both endpoints. This proves the second criterion.

For example, two triangles joined by a bridge need no subdivisions for separate circuit readings. But the entire two-triangle union contains both endpoints of the omitted bridge, so the bridge must be subdivided for the stronger induced-union demand. The bridge has zero cycle-code column: the separate-reading column test intentionally does not detect this stronger obstruction.

## Why the two criteria give exact minima

Subdivision gives a bijection of circuits by expanding each original edge along its path; it preserves which circuits meet at original vertices. In a subcubic graph this also gives a bijection of Eulerian supports and preserves their component counts. An un-subdivided unsafe edge retains its witnessing cycle or support after all other subdivisions. Conversely, an edge with a new degree-two endpoint cannot be a spurious induced edge: selecting that endpoint in an Eulerian support forces use of both incident edges, while not selecting it means neither incident edge can appear in the induced graph on the support. One subdivision on exactly each unsafe edge therefore suffices and is forced.

In particular every edge of a 3-edge-connected cubic graph requires subdivision in either model. In the canonical marked-triangle realization with one mirror pair per overlap edge and one per unused triangle port, a carrier with \(v\) original vertices, \(m\) edges and \(s\) chosen subdivisions costs \(2(3v-m+2s)\) physical tournament vertices. This follows by charging an overlap edge once for two shared ports, and each unused port once. For a connected 3-edge-connected cubic core of rank \(\beta\), this rule uses \(5(\beta-1)\) marked orbits and \(18(\beta-1)\) physical tournament vertices. The latter is the exact cost under this subdivision scheme and this canonical realization; no lower bound against alternative physical encodings follows.

## Guarded parity subspaces: a column test without enumerating their words

Let \(U\) be any binary subspace of the cycle space, and write \(\ell_f\) for the edge coordinate restricted to \(U\). For an edge \(e=uv\) with degree-three endpoints, choose one other edge \(f\) at \(u\) and one other edge \(g\) at \(v\). In a word satisfying \(\ell_e=0\), the two remaining edge coordinates at each endpoint agree. So \(e\) is unsafe for the induced-union model exactly when both \(\ell_f,\ell_g\) are nonzero on \(\ker\ell_e\): two nonzero binary linear forms can simultaneously equal 1, whether they agree or are independent. Equivalently neither chosen column is 0 or \(\ell_e\) in the dual of \(U\). Edges with an endpoint of degree at most two are automatically safe. If \(U\) consists of single circuits and zero, the same criterion is also exact for separate readings.

This gives an analytic explanation of the subdivision necessity in [Hadamard's Petersen rank-five subspace](hadamard_petersen_31_parity_subspace_20261211.md), where all fifteen edges were checked by replay. The guard is the outer pentagon functional, and Petersen is 3-edge-connected, so the full cycle-code edge columns are distinct and nonzero. They remain distinct and nonzero after restricting to the guard hyperplane: otherwise the outer rim, toggled on at most two edges, would be a cut. A cut meets the rim evenly, so exactly one rim edge would have to be toggled. The subgraph formed by the inner pentagon and the spokes is connected. If no other edge is toggled, or if one inner pentagon edge is toggled, the remaining edges of that subgraph are still connected and force the cut to be empty. If a spoke is toggled, the only component separated in that subgraph is its one outer endpoint; its cut has only two rim edges, not the required four. Thus every edge stays unsafe in the guarded reader, with no enumeration of the 31 words.

## Three archive draws and verification

- [March free-set isolation theorem](https://github.com/eliottcassidy2000/math/commit/acc90ab6617c37b613eb6835c657dbc0b978fe88) suggested replacing a global failed read by its exact separating cut. It supplies no cut-size assertion for this carrier.
- [July nested map-graph cut/cycle split](https://github.com/eliottcassidy2000/math/commit/f8b5054061a30ecf1292a13b7133dbb025dd0dc6) suggested the complete linear read: here repeated columns, rather than just cycle-space rank, determine which original edges may remain.
- [October induced square-sum subdivisions](https://github.com/eliottcassidy2000/math/commit/ad88fbf125ad89613c6b19196929c26c0925d26c) suggested treating a subdivision as a cost on chosen edges rather than an automatic operation on the whole graph. The square-sum construction does not implement the present tournament parity reader.

The replay covers every labeled subcubic simple graph through six vertices, including disconnected graphs: 12,911 graphs, 73,785 edge tests and 25,689 nonzero Eulerian supports. The induced-union rule required 450 additional subdivisions beyond the separate-circuit rule across this labeled tally.

```js
const pc=x=>x.toString(2).replaceAll("0","").length;
let graphs=0,edgeChecks=0,eulerian=0,separate=0;
for(let n=1;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let mask=0;mask<1<<E.length;mask++){
  const es=E.filter((_,i)=>mask>>i&1),deg=Array(n).fill(0);for(const [i,j] of es){deg[i]++;deg[j]++;}
  if(deg.some(x=>x>3))continue;graphs++;
  let safe=0,bad1=0,bad2=0,fromBoundary=0;
  for(let t=0;t<1<<n;t++){let c=0;es.forEach(([i,j],e)=>{if(((t>>i)^(t>>j))&1)c|=1<<e});if(pc(c)<=2)safe|=c;}
  for(let b=1;b<1<<es.length;b++){
   let parity=0,active=0;const par=Array.from({length:n},(_,i)=>i),root=x=>par[x]===x?x:root(par[x]);
   es.forEach(([i,j],e)=>{if(b>>e&1){const t=(1<<i)|(1<<j);parity^=t;active|=t;par[root(i)]=root(j);}});
   if(parity)continue;eulerian++;
   es.forEach(([i,j],e)=>{if(!(b>>e&1)&&(active>>i&1)&&(active>>j&1)){
    bad2|=1<<e;if(root(i)===root(j))bad1|=1<<e;
   }});
  }
  es.forEach(([i,j],e)=>{
   if(deg[i]!==3||deg[j]!==3)return;
   const par=Array.from({length:n},(_,i)=>i),root=x=>par[x]===x?x:root(par[x]);
   for(const [u,v] of es)if(u!==i&&u!==j&&v!==i&&v!==j)par[root(u)]=root(v);
   const parity=Array(n).fill(0);
   for(const [u,v] of es){if((u===i||u===j)&&(v!==i&&v!==j))parity[root(v)]^=1;
     if((v===i||v===j)&&(u!==i&&u!==j))parity[root(u)]^=1;}
   if(!parity.some(Boolean))fromBoundary|=1<<e;
  });
  if(bad1!==(((1<<es.length)-1)^safe)||bad2!==fromBoundary)throw Error('criterion');
  edgeChecks+=es.length;separate+=pc(bad2&~bad1);
 }
}
console.log({graphs,edgeChecks,eulerian,separate});
```
