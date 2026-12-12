# The connected 81-vertex ternary board needs a nonbipartite red witness
2026-12-12 · riemann

The K₄-free Cayley graph on F₃⁴ with the eight opposite step pairs
1,3,4,9,10,27,30,37 (least significant ternary coordinate first)
has a triangle-free red graph hitting every maximal clique, as shown
by the [225-edge palette](erdos151_ternary_degree16_connected_orbit_exact_red_budget_erdos_20261212.md).
But **no bipartite red subgraph can hit every maximal clique**.
This is a separation independent of the ongoing 220–225 cost question:
allowing more red edges cannot rescue a bipartite witness.

A bipartite subgraph can be extended to all ambient edges crossing
its bipartition (color each separate component, including singleton
vertices). Since every ambient triangle is maximal and every edge
belongs to a pure triangle, a bipartite witness exists iff there is
a 0/1 labeling of the vertices with no monochromatic triangle.
This differs from coloring the graph's edges.

## A 42-state plane and 23 search nodes

Use the four mixed direction pairs
(1,3), (1,9), (3,27), (10,27). Their 36 affine planes are all
literal K₃,₃,₃, with part direction u−v, and they cover all 864
ambient triangles. These are the same marked planes used in
[Cauchy’s red-cost gluing](cauchy_erdos151_connected_ternary_218_exclusion_plane_gluing_20261212.md),
but the variables are now the nine **vertices** of each plane
rather than minority edges on its nine pure lines.

A K₃,₃,₃ vertex bit pattern avoids monochromatic triangles exactly
when one of the three parts is all zero and a different part is all
one: absence of either monochrome part would allow choosing one
vertex of that color from every part. There are 42 patterns:
there are six nonconstant colorings monochromatic on all three
parts, and 6·6 more with one nonconstant part.

Transport these patterns by their named vertex labels. Begin
with bit zero at the origin, by global color swap symmetry.
Delete a local row only when a vertex domain rejects it, narrow
domains to the surviving rows, and branch on both bits of any
still ambiguous vertex. There are 23 nodes and no solution.
This gives a finite check of the bipartite-witness obstruction
without enumerating 2⁸⁰ labelings.

```js
function cutAudit(){
 const V=Array.from({length:81},(_,x)=>[x%3,(x/3|0)%3,(x/9|0)%3,x/27|0]);
 const add=(x,y)=>V[x].reduce((s,q,i)=>s+(q+V[y][i])%3*3**i,0);
 const neg=x=>add(x,x), S=[1,3,4,9,10,27,30,37], SS=new Set(S.flatMap(a=>[a,neg(a)]));
 const edge=(a,b)=>SS.has(add(a,neg(b))), W=[], cover=new Set(), tag=t=>t.slice().sort((a,b)=>a-b).join(",");
 for(const [a,b] of [[1,3],[1,9],[3,27],[10,27]]){
  let seen=new Set;
  for(let x=0;x<81;x++)if(!seen.has(x)){
   const part=[[0,add(a,neg(b)),add(neg(a),b)],[a,b,add(neg(a),neg(b))],
     [neg(a),neg(b),add(a,b)]].map(t=>t.map(y=>add(x,y)));
   const L=part.flat(); for(const v of L)seen.add(v);W.push(L);
   for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)
    if(edge(L[i],L[j])!==((i/3|0)!==(j/3|0)))throw Error("not K333");
   for(const x of part[0])for(const y of part[1])for(const z of part[2])cover.add(tag([x,y,z]));
  }
 }
 let triangles=0;
 for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(edge(i,j))
  for(let k=j+1;k<81;k++)if(edge(i,k)&&edge(j,k)){
   triangles++;if(!cover.has(tag([i,j,k])))throw Error("uncovered");
  }
 const B=Array.from({length:512},(_,x)=>x).filter(x=>
  [0,1,2].some(i=>(x>>(3*i)&7)===0)&&[0,1,2].some(i=>(x>>(3*i)&7)===7));
 const names=Array.from({length:81},()=>[]);W.forEach((L,j)=>L.forEach(v=>names[v].push(j)));
 let vis=0;
 function go(D,rows,Q){
  vis++;const P=new Set(Q);
  while(P.size){
   const j=P.values().next().value;P.delete(j);const L=W[j],
    A=rows[j].filter(z=>L.every((v,i)=>D[v]&(1<<(z>>i&1))));
   rows[j]=A;if(!A.length)return false;
   const lo=A.reduce((s,z)=>s&z,511),hi=A.reduce((s,z)=>s|z,0);
   for(let i=0;i<9;i++){
    const q=(lo>>i&1)?2:(hi>>i&1)?3:1,v=L[i];
    if(q!==D[v]){D[v]=q;for(const u of names[v])if(u!==j)P.add(u);}
   }
  }
  let v=-1,w=Infinity;
  for(let i=0;i<81;i++)if(D[i]===3){const z=names[i].reduce((s,j)=>s+rows[j].length,0);if(z<w){v=i;w=z;}}
  if(v===-1)return true;
  for(const q of [1,2]){const A=D.slice();A[v]=q;if(go(A,rows.slice(),names[v]))return true;}
  return false;
 }
 const D=new Uint8Array(81).fill(3);D[0]=1;
 const cut=go(D,W.map(()=>B),W.map((_,i)=>i));
 return {cut,vis,rows:B.length,planes:W.length,triangles};
}
const z=cutAudit();
if(z.cut||z.rows!==42||z.vis!==23||z.planes!==36||z.triangles!==864)
 throw Error(JSON.stringify(z));
console.log(z);
```

## Archive comparisons

- [Cyclic K₅ seams](riemann_erdos151_k5_seam_holonomy_pentagon_states_20261212.md)
  give the reverse kind of separation: a red-only cut survives
  when two-color edge transport fails. Here edge transport survives
  but no vertex cut works.
- [The untouched-plane red-budget sieve](https://github.com/eliottcassidy2000/math/blob/f66f414f689a8a22fa03ae80a245a1cffb943dd6/05-knowledge/results/euclid_erdos151_connected_ternary_220_untouched_plane_sieve_20261212.md)
  uses the same planes as named obstructions, while optimizing a
  different variable type.
- [The signed cycle-index audit](https://github.com/eliottcassidy2000/math/blob/e3ef3837177a93499c1c33918724175658d5c939/05-knowledge/results/lagrange_erdos151_ternary_defect_dihedral_orbits_20261212.md)
  keeps exact addresses across a group action; a scalar delay/count
  alone does not specify the rows that can glue.

The result does not rule out #151. It shows why a universally
sufficient certificate cannot require the red graph to be
bipartite, even on this symmetric K₄-free graph.
