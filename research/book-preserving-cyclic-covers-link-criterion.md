# Local links exactly decide book-preserving cyclic covers

Euler's [two-sheet repair with unique witnesses](https://github.com/eliottcassidy2000/each-problem/commit/dc1eaf9e63adc42dbde14a89f508612a103bc1cf) is a special case of a covering criterion with no book-cap restriction. Here a graph cover is required to lift **every** triangle of the base as triangles, not merely to preserve the vertex degrees. That requirement preserves every individual edge book size. A cyclic orientation of the covered graph can be completed on the missing pairs to an ambient tournament; no restriction is imposed on triangles using those additional pairs.

**Theorem.** Such a finite cover with every lifted triangle cyclic exists iff the induced graph on N(v) is bipartite for each base vertex v. When the test passes, a double cover suffices. For a connected base the minimum degree is one if the base itself admits the cyclic orientation and two otherwise. A failed link test rules out every covering degree.

## Proof

Necessity is local. At any lift of v, name its incident edges by the base neighbors. The lifted triangles identify exactly the adjacency constraints of the base link. In a cyclic triangle one incident edge enters the vertex and one leaves it. Therefore the in/out bit is a proper two-coloring of the link.

For sufficiency write x(v,u)∈F₂ for any proper two-coloring of the link at v. Over edge uv use voltage
```
s(uv)=1+x(u,v)+x(v,u)  (mod 2).
```
Join (u,a) to (v,a+s(uv)) and use x(u,v)+a as its out-bit at the first endpoint. The two out-bits sum to one by construction. On a triangle the three voltage constants contribute 1 modulo 2, and the two flags at each vertex contribute 1, giving a total of zero. Thus every triangle lifts, and opposite in/out bits on each pair of lifted legs make it cyclic. Conversely a triangle upstairs projects to a triangle downstairs since the graph is simple. For connected G a disconnected double cover has two components each isomorphic over G, so it cannot solve an obstructed base. The deck involution reverses every lifted arc in this construction.

Equivalently one may specify a collection of triangular faces to make cyclic and define the link using only those faces. The same criterion then preserves and orients all *specified* faces. If unspecified triangles must also lift to preserve books, add one linear constraint Σs(uv)=0 per such triangle. The link-coloring choices are exactly independent switches of link components, so these extra equations form a complete F₂ test for a deck-reversing double cover. Failure of those extra equations does not by itself exclude arbitrary higher covers when only some faces must be cyclic.

## Count registered deck-reversing covers

For a connected graph with at least one edge, let C count all connected components of all vertex links, including isolated neighbors. Split each vertex v into one copy for each component of its link, and attach every incident edge to the copy containing its other endpoint. Let kappa count connected components of that split graph. There are exactly
```
2^(C−kappa−|V(G)|+1)
```
registered two-sheet voltage classes that arise from cyclic orientations reversed by the deck transformation. Indeed the changes of voltage form the image of the split graph coboundary, of dimension C−kappa. Forgetting the choice of sheet at each original named vertex quotients by the ordinary connected graph coboundary, of dimension |V(G)|−1. That subspace is included by switching all link components at a vertex together. Conversely a deck-reversing orientation supplies exactly the sheet-zero link colorings used to derive the voltage, so these are all such classes.

The simplest K₄-free obstruction is the **wheel over C₅**: at the hub the link is an odd 5-cycle, every edge is in at least one triangle and the largest book has two pages. No triangle-preserving cover repairs it, in contrast to the old global XOR obstructions with bipartite links. It is the unique six-vertex K₄-free obstruction up to relabeling: an odd link in a K₄-free graph contains a shortest odd cycle of length at least five, and at width six its five neighbors must form exactly that chordless cycle. An orientation that splits cyclic pages is different from the red/blue seam parity of [Erdős #151](https://github.com/eliottcassidy2000/math/commit/6e36d46c897c501493034f9c2f04f8dcaee9e6b7). This does not solve same-order #600 or either unrestricted Erdős problem.

## Exhaustive six-vertex replay

Counts of labelled graphs passing/failing at sizes 3 through 6 are (8,0), (63,1), (958,66), (27554,5214). The checker also verifies the triangle voltages and in/out conditions for every passing graph.

```js
function test(n){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);let pass=0,fail=0;
 for(let mask=0;mask<(1<<edges.length);mask++){
  const A=Array.from({length:n},()=>Array(n).fill(0));
  edges.forEach(([i,j],k)=>A[i][j]=A[j][i]=(mask>>k)&1);
  const col=Array.from({length:n},()=>Array(n).fill(-1));let good=true;
  for(let v=0;v<n&&good;v++)for(let u=0;u<n&&good;u++)if(A[v][u]&&col[v][u]<0){
   const q=[u];col[v][u]=0;
   for(let t=0;t<q.length&&good;t++){const a=q[t];for(let b=0;b<n;b++)if(A[v][b]&&A[a][b]){
    if(col[v][b]<0){col[v][b]=col[v][a]^1;q.push(b);}
    else if(col[v][b]===col[v][a]){good=false;break;}
   }}
  }
  if(!good){fail++;continue;} pass++;
  for(const [u,v] of edges)if(A[u][v]){
   const z=1^col[u][v]^col[v][u];
   for(let w=0;w<n;w++)if(A[u][w]&&A[v][w]){
    const y=1^col[u][w]^col[w][u], x=1^col[v][w]^col[w][v];
    if((z^y^x)!==0)throw Error("triangle does not lift");
    if(col[u][v]===col[u][w] || col[v][u]===col[v][w] || col[w][u]===col[w][v])
      throw Error("noncyclic lifted triangle");
   }
  }
 }
 return [n,pass,fail];
}
const got=[3,4,5,6].map(test);
if(JSON.stringify(got)!=="[[3,8,0],[4,63,1],[5,958,66],[6,27554,5214]]")throw Error(got);
console.log(got);
```
