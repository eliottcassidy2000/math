# Erdős #600: same-order star insertions rule out diameter four at bad orders

Read first the [atlas’s clone card](https://github.com/eliottcassidy2000/abstract-structures/commit/3e543ded3909402742c03cc3666b27f65140d7cf), where the copy uses a new vertex, and the [same-order matching obstruction](https://github.com/eliottcassidy2000/math/commit/6071fd34e52f9cb722a069a6b2785331284ab8c1), where the new edges have disjoint endpoints. This keeps the order fixed and permits many new edges at one endpoint.

Let F_k(n) be the maximum edge count of a graph with n vertices and each edge in at least one and at most k triangles, k≥1. Put g=F_(k+1)(n)−F_k(n), the gap in part (i) of [Erdős #600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean). **If some cap-k extremizer is disconnected or has diameter at least four, then**
```
g ≥ (2D−2k−2)/(k+4) ≥ (4 F_k(n)/n−2k−2)/(k+4),
```
where D is its maximum degree. In particular all sufficiently large bounded-gap orders would have only connected extremizers of diameter at most three, each with minimum degree n exp(−O(√log n)). This restricts the missing all-orders problem; it does not solve it.

## Exact star rule

Fix an old vertex x and a subset T of its nonneighbors, excluding x. Write N=N_G(x), q(t)=|N∩N_G(t)| and b(e) for the old page count. Add x–t for every t∈T. The result meets cap k+1 **iff**
```
1 ≤ q(t)+deg_(G[T])(t) ≤ k+1                  for t∈T,
deg_(G[T∪{a}])(a) ≤ k+1−b(xa)                for a∈N.
```
The first line counts pages of a newly inserted edge. The second counts the exact gain of an old spoke xa. Every other old edge gains at most one page, with tip x, while retaining all old pages. Thus no additional conflicts are hidden. As a direct sufficient rule one can take any batch of q=1 vertices with distinct old witnesses, together with q=0 vertices supported in its induced link. No new triangle with outside tip can be counted twice under these conventions.

## Distant copy and a distance-three bound

If dist_G(x,y)≥4, allowing infinity, every w∈N_G(y) has q(w)=0. Set T=N_G(y): its internal degrees are b(yw), between one and k, so the star rule inserts d(y) edges without deletions. This is literally a neighborhood copy onto an old vertex, without erasing its old neighborhood. Swapping x and y also gives gain d(x).

If x,y are at distance three, put W=N_G(y) and C={w∈W:q(w)=0}. Copy all nonisolated vertices of G[C], gaining their number by the same rule. Each isolated vertex of G[C] has a neighbor in W−C, since G[W] has minimum degree at least one; each vertex in W−C covers at most k of them, since its degree in G[W] is at most k. Thus for any extremizer
```
|N_G(y)∩N_G(N_G(x))| = |W−C| ≥ (d(y)−g)/(k+1).
```
Also the W-vertices with q=1 can be grouped by their unique witness in N_G(x); taking one per witness is another safe budget. This is a concrete condition on the bipartite seam of the two disjoint neighborhoods that a bounded-gap diameter-three extremizer must satisfy. Diameter two is still unaddressed by the distant copy.

## Uniform degree floor and the quantitative consequence

Take a minimum-degree vertex v of an extremizer, degree δ. Delete it and any now-unsupported edges. Those were exactly edges with v as their unique tip, so their deletion cannot destroy any surviving triangle. There are at most e(G[N(v)])≤kδ/2 of them. Choose a maximum-degree vertex u distinct from v (if necessary both are tied). At most one edge uv and at most k now-unsupported edges can have been lost from its degree: when u is a neighbor of v, these edges belong to its link of degree at most k inside G[N(v)], and otherwise no such edge touches u.

Use the emptied vertex slot for a twin of u in the remaining graph. Each old edge gains at most one page, and each new edge has a supported old edge at u as its template. Hence
```
D ≤ g + (1+k/2) δ + k+1.
```
If a distance-four pair exists, distant copying gives g≥δ. Combining the inequalities yields the asserted bound. For the density statement use [Behrend’s progression-free construction](https://doi.org/10.1073/pnas.32.12.331): with index ranges L,2L,3L, plant triangles (a,a+s,a+2s) for a∈[L] and s in a progression-free subset of [L]. A triangle made of any three permitted edges forces the three offsets to form an arithmetic progression, hence they agree. Every edge has one page and the number of edges is n² exp(−O(√log n)) after padding. This implies the degree floor when g is bounded. The unrestricted all-order divergence and ratio remain open.

## Exact replay through six vertices (Node)

```js
const tally=(()=>{
const check=(x,s)=>{if(!x)throw Error(s);};
let cases=0,remote=0;
for(let n=3;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const pop=z=>{let c=0;while(z){z&=z-1;c++;}return c;};
 for(let m=1;m<1<<E.length;m++){
  const A=Array(n).fill(0), ed=E.filter((_,i)=>m>>i&1);
  for(let [u,v] of ed){A[u]|=1<<v;A[v]|=1<<u;}
  const books=ed.map(([u,v])=>pop(A[u]&A[v]));
  if(books.includes(0))continue;
  const k=Math.max(...books);
  for(let x=0;x<n;x++){
   const non=((1<<n)-1)&~(A[x]|(1<<x)), common=A.map(a=>pop(a&A[x]));
   for(let T=non;T;T=(T-1)&non){
    let admissible=true;
    for(let j=0;j<n;j++)if(T>>j&1){const p=common[j]+pop(A[j]&T);if(p<1||p>k+1)admissible=false;}
    else if(A[x]>>j&1){if(common[j]+pop(A[j]&T)>k+1)admissible=false;}
    const B=A.slice();B[x]|=T;for(let j=0;j<n;j++)if(T>>j&1)B[j]|=1<<x;
    const actual=E.every(([u,v])=>!(B[u]>>v&1)||(pop(B[u]&B[v])>0&&pop(B[u]&B[v])<=k+1));
    check(actual===admissible,"star");
    cases++;
   }
   for(let y=0;y<n;y++)if(y!==x&&A[y]&&!(A[y]&((1<<x)|A[x]))&&A.every((_,z)=>!(A[y]>>z&1)||common[z]===0)){
    const B=A.slice();B[x]|=A[y];for(let z=0;z<n;z++)if(A[y]>>z&1)B[z]|=1<<x;
    check(E.every(([u,v])=>!(B[u]>>v&1)||(pop(B[u]&B[v])>0&&pop(B[u]&B[v])<=k+1)),"remote copy");remote++;
   }
  }
 }
}
return [cases,remote];})();
if(tally[0]!==144323||tally[1]!==5642)throw Error("replay census");
console.log({starChecks:tally[0],copyChecks:tally[1]});
```
