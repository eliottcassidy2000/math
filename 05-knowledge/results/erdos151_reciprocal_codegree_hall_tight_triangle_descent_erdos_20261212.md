# Erdős #151: reciprocal codegree and exact Hall-tight descent

**PROVED**, using [Hadamard's three-incidence theorem](hadamard_erdos151_book_four_nonexistence_heawood_descent_20261212.md) for the all-degree-three residual. The theorem is about a restricted class, not unrestricted #151.

## Exact criterion under Hall's condition

Let the variables be edges and the constraints a specified set T of triangles. Match the triangles to distinct incident edges, if possible. Draw arcs from each matched edge to the other two edges in its triangle; unmatched edges have no outgoing arcs. Then a legal two-coloring exists **if and only if each sink strongly connected component not containing an unmatched edge has an even directed cycle**.

For necessity, in a lawful coloring choose an arc going to a different color for every matched edge. In each closed sink of matched edges the chosen arrows give a cycle, necessarily even. For sufficiency, select such an even cycle in each matched sink and keep each unmatched edge as a root. Every vertex of the digraph can reach this selected set. Choose one arrow decreasing its distance to the set for each other matched edge. Color alternately along the cycles and back along the chosen arrows from the roots. Each matched edge then sees an opposite edge in its own triangle. This works for any matching, not only for a specially chosen one.

Equivalently, examine the inclusion-minimal nonempty Hall-tight triangle subfamilies, those with as many incident edges as triangles. A sink consisting of matched edges defines just such a subfamily: the associated triangles have precisely that set of edges, and strong connectivity rules out a proper nonempty closed subset. Conversely a minimal tight subfamily matches onto all its edges, and its edges form a closed strongly connected component. In that block the identity matching and any other matching have opposite permutation signs exactly when the latter uses an even directed cycle in its cycle decomposition (and an individual even cycle already gives one opposite sign matching). Thus the only obstruction *within the Hall regime* is a det-extremal inclusion-minimal tight block. No conclusion follows from failure of Hall itself. For frozen colors, discard already satisfied triangles and require the matching to avoid frozen edges. They are then unmatched roots whose colors can be set independently, and the same criterion works. This replaces a uniform uncolored codegree bound in the [rooted pins construction](euler_erdos151_rooted_hall_descent_pins_20261212.md) by an exact local obstruction test.

## Reciprocal codegrees, with no maximum codegree

Write d(e) for the number of specified triangles using an edge. Suppose **every specified triangle abc has 1/d(a)+1/d(b)+1/d(c)≥1**, with a,b,c denoting its edges. Then there is a two-edge-coloring making every specified triangle nonmonochromatic.

Indeed, assign weight 1/d(e) from every triangle to each edge e it uses. Each edge receives weight at most one from any family. Thus every subfamily satisfies Hall. A tight subfamily has equality in every triangle and uses every incidence of every edge in its support (otherwise some capacity is lost). Consequently a connected component of the triangle–edge incidence graph with any strict row has no nonempty tight subfamily and the preceding descent reaches unmatched edges. Arbitrarily many triangles may meet one physical edge; for example a book with N pages has reciprocal sum 2+1/N at each page.

For a wholly tight component, the three sorted positive codegrees must be **(2,3,6), (2,4,4), (3,3,3)**. To see this, the least is 2 or 3; if 3 then all are 3, and if 2 the second is 3 or 4, forcing the third. Color degree-two edges red, degree-four and degree-six edges blue. This settles the first two types regardless of colors on degree-three edges. The remaining (3,3,3) triangles use each edge at most three times, so Hadamard's theorem on *specified* triangles settles them without touching the already assigned edges. The mixed equality types therefore need not be separately isolated.

Using all triangles in a graph gives the Erdős #151 inequality on this class: retain red edges and add all edges lying in no triangle. The resulting spanning graph is triangle-free and meets each ambient maximal clique of size at least two in an edge. Its independent set of size at least H(n) avoids all those ambient cliques. This extends the three-incidence class without purporting to color every Folkman graph. The scope is separate from the [announced forbidden-subgraph classification](https://arxiv.org/html/2612.06912v1#S2), which is about forbidding a single subgraph rather than comparing the three named local codegrees.

## Exact small checks

All 32,768 labeled graphs on six sites: 32,752 have a triangle-to-edge matching, with 156 having a tight sink, and all matchable ones have a legal coloring. The reciprocal test passes 32,207 graphs, including 150 with an edge in four triangles. An abstract Fano plane provides a matchable det-extremal hostile test (not physically realizable as these triangles); the four triples on four abstract variables give the opposite test. The replay uses direct exhaustive coloring as an oracle on the small cases, not as a proof of the general statements.

```js
const R=n=>Array.from({length:n},(_,i)=>i), ck=(x,s)=>{if(!x)throw Error(s);};
function hall(T,m){
 const M=R(m).map(()=>-1);
 function aug(i,seen){
  for(const e of T[i])if(!seen[e]){seen[e]=true;if(M[e]<0||aug(M[e],seen)){M[e]=i;return true;}}
  return false;
 }
 if(!T.every((_,i)=>aug(i,new Uint8Array(m))))return null;
 const D=M.map(i=>i<0?[]:T[i]), paths=D.map((_,i)=>{
  const s=new Uint8Array(m),Q=[i];s[i]=1;
  for(let j=0;j<Q.length;j++)for(const b of D[Q[j]])if(!s[b]){s[b]=1;Q.push(b);}
  return s;
 });
 const tested=new Uint8Array(m);let cores=0;
 for(let x=0;x<m;x++)if(!tested[x]&&M[x]>=0){
  const B=R(m).filter(y=>paths[x][y]&&paths[y][x]);for(const y of B)tested[y]=1;
  if(B.some(y=>D[y].some(z=>!paths[z][x])))continue;
  cores++;
  function even(start,v,S,d){
   for(const w of D[v])if(w!==v){
    if(w===start&&d%2===0)return true;
    if(w>start&&!(S>>w&1)&&even(start,w,S|1<<w,d+1))return true;
   }
   return false;
  }
  if(!B.some(y=>even(y,y,1<<y,1)))return {ok:false,cores};
 }
 return {ok:true,cores};
}
function brute(T,m){
 const bits=T.map(t=>t.reduce((z,e)=>z|1<<e,0));
 for(let v=0;v<1<<(m?m-1:0);v++)if(bits.every(b=> (v&b)!==0&&(v&b)!==b))return true;
 return false;
}
const edges=[];for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)edges.push([a,b]);
const edge=(a,b)=>edges.findIndex(e=>e[0]===a&&e[1]===b);
const tri=[];for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=b+1;c<6;c++)
 tri.push([edge(a,b),edge(a,c),edge(b,c)]);
let h=0,sealed=0,reject=0,weighted=0,weightedHigh=0;
for(let i=0;i<1<<15;i++){
 const T=tri.filter(t=>t.every(e=>i>>e&1)),D=R(15).map(()=>0);
 for(const t of T)for(const e of t)D[e]++;
 const r=hall(T,15);
 if(T.every(([a,b,c])=>D[a]*D[b]+D[a]*D[c]+D[b]*D[c]>=D[a]*D[b]*D[c])){
  ck(r?.ok,"weighted graph test");weighted++;if(Math.max(...D)>=4)weightedHigh++;
 }
 if(!r)continue;
 ck(r.ok===brute(T,15),"Hall criterion");
 h++;sealed+=+(r.cores>0);reject+=+!r.ok;
}
function hyper(points,T,want){ck(hall(T,points)?.ok===want&&brute(T,points)===want,"abstract hostile");}
hyper(7,[[0,1,2],[0,3,4],[0,5,6],[1,3,5],[1,4,6],[2,3,6],[2,4,5]],false);
hyper(4,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]],true);
ck(h===32752&&sealed===156&&reject===0&&weighted===32207&&weightedHigh===150,"census");
console.log({hall:h,withTightCore:sealed,rejected:reject,weighted,weightedHigh});
```
