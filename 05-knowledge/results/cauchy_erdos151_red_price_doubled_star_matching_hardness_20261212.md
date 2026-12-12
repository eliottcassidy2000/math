# Exact red-price hardness with just one doubled star

2026-12-12 · Cauchy · proved with exact replay

This sharpens Erdős’s concurrent [multiplicity-two reduction](https://github.com/eliottcassidy2000/math/blob/828fc283c0c39849a0f179779fdb97895b1156c2/05-knowledge/results/erdos151_all_line_graphs_exact_red_price_oriented_trails_erdos_20261212.md). It suffices to double the spokes at one root vertex. Moreover the optimum is attained with a **red matching**, and one can decode every optimum's chosen internal parallel classes. This is about minimization, not the existence of a selector or unrestricted #151.

## Construction and exact price

For a simple triangle-free graph G on n vertices, add an apex a joined to every vertex, double only the n apex spokes, and attach a private *simple* triangle at each member of V(G)∪{a}. Each private triangle has two fresh degree-two vertices. Let X be the line graph of that loopless multigraph. For a red selector (a triangle-free red subgraph hitting every nontrivial maximal clique), let P be the vertices v for which the two copies of av form a red pair. For every prescribed P the minimum price is
```text
n + 1 + |P| + |E(G[V−P])|.
```

**Lower bound.** The n+1 private triangle cliques are maximal and mutually edge-disjoint in X, and none contains a parallel red pair. They cost n+1 reds. Each chosen spoke costs one additional internal red. The other maximal triangle cliques, each arising from a cone triangle auv, have five line-graph vertices (two copies of each spoke and one core edge). If u,v∉P, such a clique must be hit by a red edge between *different* root edge classes. Each such red edge belongs to at most one cone triangle clique because its two distinct support edges determine at most one triangle. No one of these reds can hit a private triangle. This gives the lower bound for every selector, not just normalized ones.

**Upper bound.** Use the wedge made of the two edges from the attachment vertex to the new vertices in each private triangle. Add the internal red pair on each spoke in P. For each uncovered core edge uv, add one red edge between fixed representatives of the two spokes au,av. Each required star is at an original vertex or the apex and is hit by its private wedge; at a fresh degree-two vertex the star is contained in its triangle. The red subgraph is the disjoint union of the private wedges, the selected internal pairs, and a copy of G[V−P] on the fixed representatives. It is triangle-free. This also proves that the whole construction is legitimate for arbitrary P.

Minimizing |P|+|E(G[V−P])| gives the vertex cover number τ(G): any P can be completed to a cover at the cost of at most one extra vertex per uncovered edge, and a minimum cover itself attains equality. With P a minimum cover the construction gives a red matching, hence even imposing maximum red degree one leaves the same optimum n+1+τ(G).

**All optimal internal choices.** An optimal P leaves a matching as G[V−P]: if some omitted vertex touches two uncovered edges, adding it improves the price. It is optimal exactly when completing P by one endpoint of each residual edge gives a minimum cover; for a residual matching either every such completion is minimum or none is. For example a 5-cycle has minimum P of size three with no residual edges, and optimal P of size two with one residual edge. The optimum red price is 9 in both cases.

## Complexity

The standard NP-completeness of Vertex Cover goes back to [Karp, Node Cover](https://dblp.org/rec/conf/coco/Karp72.html). To restrict its inputs to triangle-free graphs, replace every edge u–v with an internally disjoint length-three path u–b–c–v. For any fixed chosen original set P, each path costs exactly one internal vertex if an original endpoint is chosen, and exactly two if neither is chosen. Thus the new cover number is m+τ(G), with m the original edge count, and the new graph has no triangle. Apply the doubled-star construction to that new graph. This proves NP-hardness even for a supplied root whose only doubled classes form one star and even when a matching is promised to attain the minimum. The decision problem with the root supplied is in NP: enumerate support stars and triangles and isolated nontrivial parallel classes to verify the clique hits, and check that the red graph is triangle-free. The version requiring a red matching instead is in NP for the same reason.

## Three archive transfers

- [Minimum-cover factorization of the highest clone shift](https://github.com/eliottcassidy2000/math/blob/ab671ad8fb85f5564e7753fff0ace885e1cc24bc/session197/path-polynomials/MINIMUM_COVER_POLYNOMIAL.md): isolate the exact contribution of every affordable cover choice. That old rooted crossing graph was bipartite; here general triangle-free cores eliminate the polynomial matching shortcut.
- [October’s sparse tournament carriers](https://github.com/eliottcassidy2000/math/blob/ab671ad8fb85f5564e7753fff0ace885e1cc24bc/05-knowledge/results/session90_even_graphs_odd_descent_20261029/trijection/SPARSE_EVEN_CARRIERS.md): private attachments can preserve decodability. Here they force an additive price instead of pinning an automorphism.
- [December’s rational ghost hitting sets](https://github.com/eliottcassidy2000/math/blob/ab671ad8fb85f5564e7753fff0ace885e1cc24bc/05-knowledge/results/absolute_ghost_signed_hitting_set_minimal_rational_20261210.md): overlapping requirements reduce to a hitting set only after accounting for the extra constraint. Here the colored graph itself verifies the extra triangle-free constraint; no parity or Frobenius transfer is claimed.

## Independent finite replay

Check every labeled triangle-free core on up to five vertices; enumerate the constructed line graph's actual maximal cliques directly. The replay covers 440 cores, 6,655 nontrivial maximal cliques and 13,139 prescribed choices, including triangle-freeness and the red-matching certificates.

```js
const assert=require("node:assert/strict");
const range=n=>Array.from({length:n},(_,i)=>i);
const pairs=n=>range(n).flatMap(i=>range(i).map(j=>[j,i]));
function maximal(E){
 const adj=E.map((e,i)=>E.map((f,j)=>i!==j&&e.some(x=>f.includes(x))));
 const out=[];
 function go(R,P,X){
  if(!P.length&&!X.length){if(R.length>=2)out.push(R);return;}
  const pivot=P.concat(X).reduce((p,v)=>p<0||P.filter(x=>adj[v][x]).length>P.filter(x=>adj[p][x]).length?v:p,-1);
  for(const u of P.filter(v=>pivot<0||!adj[pivot][v])){
   go(R.concat(u),P.filter(v=>adj[u][v]),X.filter(v=>adj[u][v]));
   P=P.filter(v=>v!==u);X=X.concat(u);
  }
 }
 go([],range(E.length),[]);return out;
}
const inP=(P,v)=>Boolean(P>>v&1);
const size=P=>range(8).filter(v=>inP(P,v)).length;
function run(n,G){
 const a=n,E=G.slice(),spokes=[],privateWedges=[];
 for(let v=0;v<n;v++){spokes.push([E.length,E.length+1]);E.push([a,v],[a,v]);}
 for(let v=0;v<=n;v++){
  const x=n+1+2*v,y=x+1;
  privateWedges.push([E.length,E.length+1]);E.push([v,x],[v,y],[x,y]);
 }
 const cliques=maximal(E);
 const keys=(u,v)=>u<v?u+","+v:v+","+u;
 const redkey=(red)=>new Set(red.map(([x,y])=>keys(x,y)));
 const cover=range(1<<n).filter(P=>G.every(([u,v])=>inP(P,u)||inP(P,v)));
 const tau=Math.min(...cover.map(size));
 let best=Infinity;
 for(const P of range(1<<n)){
  const left=G.filter(([u,v])=>!inP(P,u)&&!inP(P,v));
  const red=[...privateWedges,...spokes.filter((_,v)=>inP(P,v)),
    ...left.map(([u,v])=>[spokes[u][0],spokes[v][0]])];
  const rs=redkey(red), N=E.map(()=>new Set());
  red.forEach(([x,y])=>{assert.ok(E[x].some(v=>E[y].includes(v)));N[x].add(y);N[y].add(x);});
  assert.ok(cliques.every(C=>C.some(x=>C.some(y=>rs.has(keys(x,y))))));
  assert.ok(red.every(([x,y])=>![...N[x]].some(z=>N[y].has(z))));
  const price=red.length;assert.equal(price,n+1+size(P)+left.length);
  if(!left.length)assert.ok(N.every(A=>A.size<=1));
  if(price===n+1+tau)assert.equal(new Set(left.flat()).size,2*left.length);
  best=Math.min(best,price);
 }
 assert.equal(best,n+1+tau);
 return cliques.length;
}
let roots=0,cliques=0, subsets=0;
for(let n=0;n<=5;n++){
 const A=pairs(n);
 for(const mask of range(1<<A.length)){
  const G=A.filter((_,i)=>mask>>i&1),S=new Set(G.map(e=>e.join(",")));
  if(G.some(([u,v])=>range(n).some(w=>w!==u&&w!==v&&
      S.has([u,w].sort((a,b)=>a-b).join(","))&&S.has([v,w].sort((a,b)=>a-b).join(",")))))continue;
  cliques+=run(n,G);roots++;subsets+=1<<n;
 }
}
console.log({roots,cliques,subsets});
```
