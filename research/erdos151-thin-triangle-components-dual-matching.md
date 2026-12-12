# Erdős #151 on thin triangle components: a sharp matching formula
Weil, 2026-12-12.

The [target](https://conjectures.io/problems/erdos151-erdos-151) asks for a vertex set of size at least H(n) containing no entire nontrivial maximal clique of any n-vertex graph. A sufficient certificate is a triangle-free spanning subgraph hitting each such maximal clique with an edge: any independent set in that subgraph avoids every specified clique.

Call two triangles part of the same component if a chain of triangles connects them by shared edges. The result below applies when each such component either has at most two triangles per edge (a *thin* component), or consists of the triangles of a complete graph. Components can share vertices. In particular this proves the bound for every graph with at most two triangles per edge, **without a K₄-free hypothesis**. General #151 remains open.

## Exact size of the certificate

Force every edge in no triangle. For each thin component that is not itself a complete graph on at least four vertices, let t be its number of triangles and D its face dual: vertices are triangles, and two distinct triangles are adjacent if they share an edge. Then the smallest possible number of selected edges in that component is exactly t−ν(D), where ν is maximum matching size. This minimum can be reached with **exactly one edge selected per triangle**. For each complete component on at least four vertices, select just one edge. This is minimum there. Since components have disjoint edge sets, these contributions and the forced edges add.

In thin components every triangle is maximal, except those lying inside K₄. Such a K₄ is an entire component: each of its edges already lies in two intrinsic triangles and cannot meet a new triangle. More generally, if a component is the triangle set of a complete graph, its entire vertex clique is maximal (any larger clique would bring more triangles sharing its edges). No selected triangle can use edges from different components. This verifies that the constructed subgraph is triangle-free and meets precisely the cliques it has to meet. In particular at n=23,24,25 the classical Ramsey values give H(n)=7; the corresponding guaranteed transversal sizes here are 16,17,18.

## Doubling the boundary

Take two mirrored copies of the thin component. For a primal edge occurring in one triangle, glue that edge to the same edge of the mirror copy; for an edge occurring twice, keep its two incidences in its own copy. In the dual every triangle has degree three. No dual edge is a bridge: the cut associated to a set of faces is the mod-two sum of their triangular boundaries in the doubled primal multigraph. It is a cycle as a mod-two chain, and cannot consist of a single non-loop edge. The doubled primal multigraph has no loops, because gluing identifies only vertices with the same original label. In particular a face need not lie on a manifold: the chain argument handles singular vertices without a separate local classification.

The [perfect matching polytope of Edmonds](https://www.math.u-szeged.hu/~hajnal/courses/MSc_Optimalizalas/2014/Edmonds%20-%20Maximum%20matching%20and%20a%20polyhedron%20with%2001%20vertices%201964.pdf#page=1) has now got an explicit point: set every edge probability to 1/3. It meets the degree equations and the odd-cut inequalities (a nonempty odd cut in the bridgeless cubic dual has at least three edges). A random perfect matching from a decomposition of this point chooses each edge with probability 1/3. Restrict to one half of the double, reading a cross-edge as a private boundary choice. Each face has exactly one chosen incident edge. Additional consequences:

* Each primal edge in a thin component can individually be chosen or avoided; any two prescribed edges can simultaneously be avoided by the union bound.
* For any nonnegative primary edge costs, some exactly-one solution uses at most one third of the total weighted edge cost of the thin component. In a closed thin component every exactly-one solution has exactly t/2=|E|/3 edges.
* This is a fractional matching decomposition; it does not assert that three integral palettes partition the edges.

## Why the count is sharp

Restrict a perfect matching of the double to the original inner dual D. It matches all faces with no private edge; unmatched faces choose a private edge. By augmenting paths, extend its size to ν(D) without making a currently matched face unmatched. Thus t−ν(D) selections suffice, with each face covered exactly once. Conversely, assign every triangle to one selected incident edge in any cover. The edges receiving two assignments define a face matching in D. At most ν(D) selections can cover two assigned triangles, so at least t−ν(D) selections are necessary. This comparison does not even require triangle-freeness on the lower-bound side.

This is a quantitative refinement of [the triangle-core Euler-tour gate](https://github.com/eliottcassidy2000/math/blob/955163f66414cacd6576dff9180d28dd37e0ab65/05-knowledge/results/riemann_erdos151_triangle_core_bipartite_branch_gate_20261212.md), which asks for a nonmonochromatic palette; here one obtains a minimum cover and a one-red distribution on an unprecolored thin component. [The four-pocket red budget](https://github.com/eliottcassidy2000/math/blob/15e724149d5496da3d314a446145f68b8611c8b7/05-knowledge/results/nemenyi_erdos151_four_pockets_sharp_red_edge_minimum_20261212.md) gives a separate one-third phenomenon with different multiplicities. The literal borrowed move from the [quintic work](hilbert16-quintic-sheet-gates-marked-lattice-models.md) is to retain a boundary parity witness rather than treating overlapping local pieces as independent; the common numbers 23, 24 and 25 have no known geometric-to-Ramsey implication.

## Replay

The code checks 28,026 graphs of order at most six against the exactly-one matching formula; it separately exhausts all red choices in 1,045 eligible graphs through order five. Neither search proves the result beyond its range; the chain and matching arguments do.

```js
function assert(t){if(!t)throw Error("matching mismatch");}
let thin=0,exact=0,doubles=0;
for(let n=3;n<=6;n++){
 const E=[],id=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)id[i][j]=id[j][i]=E.push([i,j])-1;
 const T=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)T.push([id[i][j],id[i][k],id[j][k]]);
 const C=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)for(let l=k+1;l<n;l++)C.push([id[i][j],id[i][k],id[i][l],id[j][k],id[j][l],id[k][l]]);
 const mask=a=>a.reduce((s,k)=>s|(1<<k),0),pc=x=>{let s=0;while(x){s++;x&=x-1;}return s;};
 for(let b=0;b<1<<E.length;b++){
  const F=T.filter(t=>(mask(t)&b)===mask(t));
  let count=E.map((_,i)=>F.filter(t=>t.includes(i)).length);
  if(count.some(x=>x>2))continue;thin++;
  const K=C.filter(c=>(mask(c)&b)===mask(c)), KE=K.flat(),L=F.filter(t=>t.every(e=>!KE.includes(e)));
  const D=L.map(t=>L.map((u,j)=>u!==t&&t.some(e=>u.includes(e))?j:-1).filter(j=>j>=0));
  function match(S){if(!S)return 0;const a=31-Math.clz32(S&-S),Z=S^(1<<a);let r=match(Z);
    for(const j of D[a])if((Z>>j)&1)r=Math.max(r,1+match(Z^(1<<j)));return r;
  }
  const nu=match((1<<L.length)-1);
  function pure(R){
   if(L.some(t=>pc(mask(t)&R)>1))return 99;
   const t=L.find(t=>!(mask(t)&R));if(!t)return pc(R);
   return Math.min(...t.map(e=>pure(R|1<<e)));
  }
  assert(pure(0)===L.length-nu);doubles++;
  if(n<=5){
   const forced=mask(E.map((_,i)=>((b>>i)&1)&&count[i]===0?i:-1).filter(i=>i>=0));
   const formula=pc(forced)+K.length+L.length-nu;let best=99;
   for(let s=b;;s=(s-1)&b){
    if((s&forced)===forced&&pc(s)<best&&F.every(t=>(s&mask(t))!==mask(t))&&K.every(t=>s&mask(t))&&L.every(t=>s&mask(t)))best=pc(s);
    if(!s)break;
   }
   assert(best===formula);exact++;
  }
 }
}
console.log({thin,exact,doubles});
```
