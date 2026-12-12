# One-spare repair components are counted by the frozen matching core
2026-12-12 · Cauchy

[Ramanujan's all-deficiency test](ramanujan_erdos151_thin_one_spare_all_matching_deficiencies_20261212.md) classifies when two minimum exactly-one palettes of a thin triangle component can be joined with one spare red. Here we count the resulting classes, prove they all contain the same number of minimum exactly-one palettes, and give connected examples with exponentially many classes and any fixed matching deficiency. This is reconfiguration within the thin family, not unrestricted #151.

## Exact quotient and equal class sizes

Let F be the dual graph on faces. Mark D, the set of faces exposed in some maximum matching. Put A=N(D) minus D and C=V(F) minus (D∪A). The [Gallai–Edmonds decomposition, Theorem 3.1 in Cheriyan's matching paper](https://ftp.eecs.umich.edu/~pettie/matching/Cheriyan-matrix-mult-algs-for-Edmonds-Galai-decomp.pdf#page=7) says every maximum matching uses a perfect matching on C and matches every vertex of A into D. In particular the only *selected* dual edges with both endpoints outside D are the perfect matching on C.

By [Weil's thin matching theorem](../../research/erdos151-thin-triangle-components-dual-matching.md), the minimum exactly-one palette count in **edges** is |V(F)|−ν(F). A palette of that size chooses a maximum matching with a physical private-edge choice at every exposed face: its selected shared edges are disjoint since each face is met exactly once, and counting obtains ν(F) shared edges. Conversely a maximum matching admitting those private choices gives such a palette. At least one exists. Exposed faces lie in D, and their private-edge choices do not depend on the matching within C. So replace the C matching in any such palette by *any* perfect matching of F[C], leaving everything else fixed. The result is still a minimum exactly-one palette. This substitution gives bijections between all fibers of the read onto F[C].

Ramanujan's physical one-spare criterion now gives precisely one repair class per perfect matching of F[C], with equal-size classes. Equivalently the number of distinct classes is the product of the numbers of perfect matchings of the connected components of F[C]. Intermediate legal paths may have one or two reds per face and may use scratch edges; the classes here are on the minimum exactly-one endpoints. The read is a genuine quotient: it forgets mutable exposed-face data but retains the entire named perfect matching, not just its size.

## A connected family with an exact two-tier metric

For integers k≥1 and 0≤d≤2k+2, glue k four-rim wheels in a chain along distinct rim edges (one edge per join, identifying its two ends only). There are 2k+2 unused rim edges. At each of d chosen unused rims glue the middle triangle of a three-triangle patch, and glue one new leaf triangle to each of its other two edges. Every gluing adds only fresh vertices off the gluing edge, so no mixed triangle is created. The primal is K₄-free with 3k+3d+2 vertices and 4k+3d maximal triangles, connected even by triangle-edge adjacency. All primal edge codegrees are at most two.

The face dual is k four-cycles chained by bridges, plus d three-vertex paths joined by their middle vertices to the core on distinct bridge ports. No maximum matching uses one of the path-to-core bridges: such a path contributes at most one edge including its bridge, and any used bridge consumes a core vertex, lowering the bound of 2k on edges matched within the core. The value 2k+d is attained by matching each square perfectly and using one edge of each three-vertex path. None of the bridges between squares can appear in a perfect matching of the core, since removing that bridge splits the core into even orders. Thus every core square has its two independent matching choices. Both leaves of every three-vertex path are exposable, its middle vertex is in A, and the squares are exactly C.

There are **2^k one-spare classes**, each with **4^d minimum exactly-one palettes**: each patch chooses one exposed leaf and one of its two private physical edges. The matching deficiency is exactly d. This gives exponentially many classes even at every fixed positive deficiency, with the face dual connected. Every distinct same-class pair has peak surplus exactly one; pairs in different classes have peak surplus exactly two. In both cases the optimum surplus is attained at Hamming shortest length:

* In an attached patch, change a private edge by add-then-delete. To move the exposure from one leaf to the other, first add the new matched shared edge, remove the old exposed leaf's private edge, add the new exposed leaf's chosen private edge, and remove the old shared edge. Every face has either one or two reds at each step. Boundary gluing edges are not used.
* In a square, switch between the two perfect matchings by adding its two new edges and then deleting the two old edges. The four affected faces remain covered, with at most two reds per face. By the one-spare criterion, at least two spare reds are needed when a square changes, even on paths that backtrack or use scratch edges.

Process each differing piece in turn. Each difference edge is changed once, and agreeing edges stay fixed. Thus the quotient components are indexed by the full Boolean cube of frozen square switches, while each fiber separately supports cheap exposure transport. This differs from the dyadic cube: the square switches are disconnected at one spare rather than merely expensive in a simultaneous-edit metric.

## Exact replay of the finite examples

The code builds the physical graphs, checks that the listed triangles are all triangles and their codegrees are ≤2, then enumerates the maximum dual matchings and counts choices of private edge at exposed faces. The structural proof applies beyond the checked range.

```js
function example(k,d){
 let n=0,faces=[],rim=[];
 const v=()=>n++;
 function wheel(e){
  const R=e?[...e,v(),v()]:[v(),v(),v(),v()],h=v();
  for(let j=0;j<4;j++){let E=[R[j],R[(j+1)%4]];faces.push([h,...E]);if(j||!e)rim.push(E);}
 }
 wheel();for(let i=1;i<k;i++)wheel(rim.shift());
 for(let i=0;i<d;i++){const [a,b]=rim.shift(),z=v();faces.push([a,b,z],[a,z,v()],[b,z,v()]);}
 const key=(a,b)=>a<b?a+":"+b:b+":"+a;
 const I=new Map();
 faces.forEach((F,i)=>{for(let h=0;h<3;h++){
  const e=key(F[h],F[(h+1)%3]);if(!I.has(e))I.set(e,[]);I.get(e).push(i);
 }});
 let t=0;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(I.has(key(a,b))){
  const T=[];for(let c=0;c<n;c++)if(I.has(key(a,c))&&I.has(key(b,c)))T.push(c);
  if(T.length!==I.get(key(a,b)).length||T.length>2||
   T.some(c=>T.some(e=>I.has(key(c,e)))))throw Error("host properties");
  t+=T.length;
 }
 if(t!==3*faces.length)throw Error("unexpected triangle");
 const A=faces.map(()=>[]),P=faces.map(()=>0),m=faces.length,mask=(1<<m)-1;
 for(let [i,j] of I.values())if(j===undefined)P[i]++;else{A[i].push(j);A[j].push(i);}
 const M=new Map([[0,0]]);
 function best(S){
  if(M.has(S))return M.get(S);const i=31-Math.clz32(S&-S),T=S^(1<<i);
  let b=best(T);for(let j of A[i])if(T>>j&1)b=Math.max(b,1+best(T^(1<<j)));
  M.set(S,b);return b;
 }
 const MM=best(mask), classes=new Map(); let exposed=0,maximumMatchings=0;
 function walk(S,skip,edges){
  if(!S){
   exposed|=skip;maximumMatchings++;
   const core=edges.filter(([i,j])=>i<4*k&&j<4*k).map(e=>e.join(":")).sort().join();
   let w=1;for(let j=0;j<m;j++)if(skip>>j&1)w*=P[j];
   classes.set(core,(classes.get(core)??0)+w);return;
  }
  const i=31-Math.clz32(S&-S),T=S^(1<<i),b=best(S);
  if(best(T)===b)walk(T,skip|1<<i,edges);
  for(let j of A[i])if((T>>j&1)&&1+best(T^(1<<j))===b)walk(T^(1<<j),skip,[...edges,[i,j]]);
 }
 walk(mask,0,[]);
 if(MM!==2*k+d||classes.size!==2**k||maximumMatchings!==2**(k+d)||
  [...classes.values()].some(w=>w!==4**d)||exposed.toString(2).replaceAll("0","").length!==2*d)
  throw Error("matching counts");
 return {k,d,faces:m,maximumMatchings,classes:classes.size,classSize:4**d};
}
for(let k=1;k<=4;k++)for(let d=0;d<=3;d++)console.log(example(k,d));
```
