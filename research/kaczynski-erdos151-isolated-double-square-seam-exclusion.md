# The isolated double-square seam is also impossible: bipartite square density at least 1/4
2026-12-22. Continue the [isolated-square exclusion](https://github.com/eliottcassidy2000/math/commit/aff77e9242f65441d1ba3043e7610ef703c4ec7b). Same physical, fully pinched, cubic triangle-free H model; assume H bipartite.

**Theorem.** The intersection graph of the squares has no component of size one or two. Consequently every component of that intersection graph has at least three squares, and m≤4S. This applies to arbitrarily large H, independent of how exterior ports connect. It does not yet eliminate clusters of three or more squares.

## Two-square geometry
Two distinct squares sharing a vertex in a cubic graph must share an edge. If they share a length-two path, their union consists of three two-edge paths between two vertices, and the two other paths form a third square. If they share opposite edges they use the same four vertices, impossible in a triangle-free graph unless identical. Thus a component of exactly two squares is the ladder on six vertices: central edge 01, two paths 0-2-3-1 and 0-4-5-1. Four spokes leave vertices 2,3,4,5. No spoke can belong to a square, or it would enlarge the square-intersection component. No spoke can join two vertices inside the six-vertex patch, since a missing color-compatible pair has distance three (hence would create a third square).

## Exact local capacity certificate
Each physical site is an H-edge. Retain all 7 actual matching bits on the patch, and the four exterior spoke sites, but don't guess or choose any matching at the spokes. An internally determined return uses two internal seams. A terminal pair that is neither high-face adjacent nor a known actual closing pair requires a physical adjacency. Count that adjacency on both terminal sites regardless of direction.

Why can no unknown exterior matching make such a return a known closing pair? The return's middle path has length two between vertices of the patch. A witnessing closing connector either gives a triangle, a pentagon, or a square that contains the connector. Triangles and pentagons are ruled out by bipartiteness. If that connector is not an internal edge, the square would contain a spoke, contrary to the isolated cluster. Similarly two terminal spokes cannot share their outer endpoint and form a high-face return: their four-edge return walk would be a square containing a spoke. Thus modeling the four spoke outer endpoints as distinct stub labels is exact for the local test. Any duplicate low label requires a square containing both connectors and both opposite terminal edges; all such duplicates are already read by the seven internal matching bits. If a site has d_i duplicates (the length of its multiset of internal closing labels minus the number of distinct labels), it has at most 1+d_i *additional* neighbors available: one extra center plus d_i unmarked low arms. Unknown ordinary closures may consume more capacity, but cannot increase it.

The following exhaustive 128-case replay proves every chart overspends at least one capacity. Edge order is central, left path, right path, then four spokes; bits use the displayed adjacency-list order and are all enumerated. Return terminal sets are symmetrized. This is a necessary physical test and ignores all externally determined returns, so exclusion is uniform over every exterior gluing.

```js
const E=[[0,1],[0,2],[2,3],[3,1],[0,4],[4,5],[5,1],[2,6],[3,7],[4,8],[5,9]];
const adj=Array.from({length:10},()=>[]);
E.forEach(([u,v],i)=>{adj[u].push(i);adj[v].push(i)});
const hist={};let survivors=0;
for(let mask=0;mask<128;mask++){
 const M=[],O=[],L=E.map(()=>[]);
 for(let e=0;e<7;e++){
  let [u,v]=E[e],p=adj[u].filter(x=>x!==e),q=adj[v].filter(x=>x!==e);
  M[e]={};O[e]={};
  for(let k=0;k<2;k++){
   let a=p[k],b=q[k^((mask>>e)&1)],c=q[k^1^((mask>>e)&1)];
   M[e][a]=b;M[e][b]=a;O[e][a]=c;O[e][c]=a;L[a].push(b);L[b].push(a);
  }
 }
 let R=E.map(()=>new Set);
 for(let i=0;i<E.length;i++)for(let v=0;v<7;v++){
  let f=O[v][i];if(f===undefined||f>=7)continue;
  let x=M[f][v];
  if(E[i].some(u=>E[x].includes(u))||L[i].includes(x))continue;
  R[i].add(x);R[x].add(i);
 }
 let D=L.map(a=>a.length-new Set(a).size);
 let k=R.findIndex((r,i)=>r.size>1+D[i]);
 if(k<0)survivors++;else hist[k]=(hist[k]||0)+1;
}
if(survivors!==0)throw Error('surviving chart');
console.log(hist);
// 0:18, 1:48, 2:44, 3:3, 4:5, 5:3, 7:5, 9:2
```

## All-order consequence
Every vertex belongs to a square by the radius-zero theorem. Let c count connected components of the intersection graph of squares. A spanning-tree ordering in each component of s squares adds at most 2 new vertices per square after the first (each new square shares at least an edge with its parent). Thus n≤2S+2c. Since each component now has at least three squares, c≤S/3, hence n≤8S/3 and m=3n/2≤4S. This is a stronger necessary density condition than m≤9S/2.

Next exact obstruction: classify the connected three-square clusters, including repeated two-edge path configurations. No general #151 proof is claimed.
