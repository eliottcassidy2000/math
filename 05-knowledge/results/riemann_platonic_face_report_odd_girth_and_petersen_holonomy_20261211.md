# The 3-to-5 rounding transition across tilings, Platonic duals, and the Petersen cover

2026-12-11. Consider the following geometric report model: on each regular polygon face, the only candidate reports are its *boundary edges*, and its retained boundary must still be connected. A report on a shared side is one physical report, not two. This is cut distance one on each face cycle. It is deliberately different from the full-clique availability model on clock layers of larger cut target.

A face cycle stays connected precisely when at most one of its edges is omitted. Hence the weighted savings from omissions are a maximum-weight matching in the face-adjacency dual graph. In a finite patch, a boundary side is a dual edge to a private leaf, which does not change the dual odd cycles. The [Edmonds odd-set inequalities](https://www.math.u-szeged.hu/~hajnal/courses/MSc_Optimalizalas/2014/Edmonds%20-%20Maximum%20matching%20and%20a%20polyhedron%20with%2001%20vertices%201964.pdf) enforce the full matching polytope; retaining just one degree inequality per face gives the fractional matching LP.

## Exact worst-case savings gap

Over nonnegative report weights, the worst ratio of LP savings to integral savings on a dual graph of odd girth g is g/(g−1). A bipartite dual has ratio 1. This is a statement about the ratio of savings, not the ratio of costs of the retained reports.

To prove it, use an extreme fractional optimum. After removing all unit edges and the vertices they meet, every component of its fractional support is an odd cycle at value 1/2. Indeed the number of fractional edges must be at most the number of tight vertex constraints on that component. A vertex with support degree one is slack. The count excludes a tree (two slack leaves), and forces each other component to be a cycle with every vertex tight; an even cycle still permits an alternating perturbation. On an odd cycle of length ℓ, the ℓ maximum-cardinality matchings each have (ℓ−1)/2 edges, and their average weight is (ℓ−1)/(2ℓ) times the total cycle weight. So one matching retains at least (ℓ−1)/ℓ of that component's fractional weight. Components round separately. Giving weight one to the edges of a shortest odd cycle and zero elsewhere attains the ratio.

| Primal face geometry | Dual carrier | Worst savings gap |
| --- | --- | --- |
| Triangular plane tiling | Hexagonal honeycomb | 1 |
| Square plane tiling | Square grid | 1 |
| Hexagonal plane tiling | Triangular grid | 3/2 once three faces around a vertex are present |
| Tetrahedron | Tetrahedral graph | 3/2 |
| Cube | Octahedral graph | 3/2 |
| Octahedron | Cube graph | 1 |
| Dodecahedron | Icosahedral graph | 3/2 |
| Icosahedron | Dodecahedral graph | 5/4 |

For plane tilings the entries apply to finite patches, with the value for hexagonal faces achieved as soon as the indicated local triangle exists. For the five solids the *uniform-weight* gap is nevertheless one, since each dual has a perfect matching. Examples are an arbitrary perfect matching in K4, one edge between each pair of parts in K_{2,2,2} with different endpoints, parallel edges of the cube, and all spokes of the generalized Petersen drawing of the dodecahedron. For the icosahedral graph use its two pentagonal vertex belts and the two poles: match each pole to one vertex in its belt and match the remaining length-four path in each belt. Uniform weights therefore hide the 3-to-5 distinction that the extremal weighted read detects.

## What the pentagon does on the dodecahedral double cover

For any double cover of a graph and weights pulled back from its base, the fractional optimum upstairs is exactly twice that downstairs: lift a base optimum, and project any upstairs solution by averaging the two lifts of each edge. In this restricted upstairs weighted problem the worst gap is governed by the shortest odd base cycle that lifts to *two* odd cycles (equivalently has trivial cover holonomy). If there is no such base cycle, the restricted gap is one. To prove the upper bound, take a base half-integral optimum and lift its components. Unit edges lift to unit matchings. Odd cycles that join into one even cycle round losslessly by taking its better alternating matching. Split odd cycles round with the same loss as in the preceding theorem. Weighting only a shortest split odd cycle proves sharpness.

The [antipodal dodecahedral projection](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/double-covers-of-graphs/4C6C74E71345E1C2C1048853BF638F4D) from G(10,2) to the Petersen graph G(5,2) gives both behaviors among pentagons. The outer C5 lifts to a single C10, giving integral and fractional savings 5 upstairs. The inner C5 lifts to two C5s, giving integral savings 4 and fractional savings 5. In fact six of the twelve base pentagons are of each type. The count is literal: the base has the outer and inner rings and five two-spoke pentagons of each possible allocation of the three ring edges. Upstairs there are the two inner rings and ten two-spoke pentagons (the outer section has length two and the inner section length one). Four spokes cannot fit in length five because consecutive spokes would immediately backtrack. Each split base pentagon therefore accounts for exactly two of those twelve upstairs pentagons.

This gives a local geometric instance of the degree-two cycle to cubic Petersen dictionary: the odd cycle length changes the relax-and-round loss, but the number five alone is not the invariant. The lift has to retain whether that pentagon returns to its starting sheet. It is not a global Frobenius or absolute-shtuka construction.

## Exact pentagon replay

```js
const mod=(x,n)=>(x%n+n)%n;
function GP(n,k){
 return Array.from({length:2*n},(_,v)=>v<n?[mod(v-1,n),mod(v+1,n),v+n]:
  [n+mod(v-n-k,n),n+mod(v-n+k,n),v-n]);
}
function cycles(G,l){
 const out=[];
 function dfs(root,A){
  if(A.length===l){if(A[1]<A[l-1]&&G[A[l-1]].includes(root))out.push(A);return;}
  for(const j of G[A[A.length-1]])if(j>root&&!A.includes(j))dfs(root,[...A,j]);
 }
 for(let i=0;i<G.length;i++)dfs(i,[i]);return out;
}
const G=GP(5,2),D=GP(10,2),quot=v=>v<10?v%5:5+v%5;
if(cycles(G,3).length||cycles(D,3).length||cycles(G,5).length!==12||cycles(D,5).length!==12)throw Error("cycle count");
const stays=[0,0];
for(const c of cycles(G,5)){
 let x=c[0]<5?c[0]:c[0]+5,start=x;
 for(const j of [...c.slice(1),c[0]]){
  x=D[x].find(v=>quot(v)===j);if(x===undefined)throw Error("cover");
 }
 stays[+(x===start)]++;
}
if(stays.join()!=="6,6")throw Error("monodromy split");
console.log({joined:stays[0],split:stays[1]});
```
