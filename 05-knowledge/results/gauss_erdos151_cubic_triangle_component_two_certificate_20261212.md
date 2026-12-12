# Erdős #151: a cubic triangle component gives one of two certificates

**Proved.** Let \(G\) be a finite simple \(K_4\)-free graph, and suppose every edge is in at most three triangles. Either \(G\) has a triangle-free spanning subgraph meeting every nontrivial maximal clique in an edge, or there is an explicitly specified free set of size at least \(s+\alpha(G[U])\), with the local lower bound on \(|U|\) below. This second certificate uses the geometry of a saturated triangle component; it does not require classifying its possible global shapes. It yields an alternative proof for the triangle-multiplicity-three sector at orders 40 and 41, rather than an extension of the contemporaneous broader \(K_4\)-free result for \(H(n)\le10\). The unrestricted problem remains open.

Write \(\beta(G)\) for the largest size of a vertex set containing no whole nontrivial maximal clique, and \(H(n)\) for the least independence number of a triangle-free \(n\)-vertex graph. The first certificate gives \(\beta(G)\ge H(|V(G)|)\).

## 1. When to color

Make a 3-uniform incidence hypergraph with the edges of \(G\) that lie in a triangle as vertices and the triangles of \(G\) as hyperedges. Connectedness here means connectivity through shared graph edges, not through shared graph vertices. A component that is not 3-regular is 2-colorable by [Henning–Yeo's subcubic hypergraph theorem](https://www.sciencedirect.com/science/article/pii/S0195669813000607).

Call a 3-regular component saturated, and let \(K\) be its underlying graph. Every \(K\)-edge is in exactly three triangles, all in \(K\); every active vertex link \(K[N_K(v)]\) is therefore cubic. Also \(G[N_K(v)]=K[N_K(v)]\), since an extra edge between two \(K\)-neighbors would form a triangle touching a \(K\)-edge and hence belong to the same component. The links are triangle-free by \(K_4\)-freeness.

If a link is bipartite, delete all triangles through its vertex \(v\) and all spoke variables \(vw\). Each remaining nonempty incidence component has an edge variable shared with a deleted triangle. Indeed, a shortest incidence path out of that component in the original component first crosses to a deleted triangle, and the crossing variable cannot be a spoke, since it belongs to a surviving triangle. Thus it loses degree and Henning–Yeo colors the residual component. Color the spokes by the two classes of the bipartite link. Every deleted triangle has opposite-colored spokes regardless of its base-edge color. This colors the whole component, including the case of an empty residual.

If all components color, keep the red edges and all edges in no triangle. This spanning graph is triangle-free, hits every maximal triangle and every maximal edge, and its independent sets are free in \(G\).

## 2. When to take the link itself

Otherwise choose a saturated component with no bipartite link. Its active degrees are even and at least eight. To see the lower bound, any nonbipartite triangle-free cubic graph on at most six vertices would contain a chordless 5-cycle; each of its five vertices would have to send its third edge to the only possible outside vertex, impossible in a cubic graph.

Fix any \(v\) in this component, let \(S=N_K(v)\), \(s=|S|\), and \(W=V(G)\setminus(S\cup\{v\})\). The entire set \(S\) is free even in \(G\), since any clique in \(S\) extends by \(v\). Define \(U\subseteq W\) by excluding precisely vertices that have an edge to \(S\) lying in no triangle, or that are adjacent to both endpoints of an edge in \(S\). Every independent \(I\subseteq U\) can be added to \(S\): a newly completed maximal clique would have to use exactly one vertex of \(I\) and would contradict one of those two exclusions. Hence
\[
  \beta(G)\ge s+\alpha(G[U]).
\]

More precisely, put
\[
 B=\sum_{w\in S}(d_K(w)-4),\qquad
 A=\sum_{w\in S}(d_G(w)-d_K(w)).
\]
There are \(B\) \(K\)-edges from \(S\) to \(W\), since every \(w\in S\) has one spoke and three edges in the link. There are at most \(A\) lone crossing edges. Any vertex excluded by a triangle uses at least two of the \(B\) edges, because its triangle touches an edge within \(S\) belonging to \(K\). Thus
\[
 |U|\ge n-1-s-A-\lfloor B/2\rfloor.
\]
The two costs are different: a lone edge uses one unit of the external budget, and a triangle exclusion uses two units of the internal budget. In particular if \(\Delta(G)\le D\), then \(d_K(w)\ge8\) gives \(A+B/2\le s(D-6)\), so
\[
 |U|\ge n-1-s(D-5).
\]
For any target \(h>s\), this implies \(\beta(G)\ge h\) whenever \(n\ge1+s(D-5)+R(4,h-s)\), by applying Ramsey to \(G[U]\). A target \(h\le s\) is automatic. In the alternative where all components were colored the first certificate is available instead.

## 3. Exact thresholds and relation to the seminar

* If \(\Delta\le7\), there is always a triangle-free selector.
* If \(\Delta\le8\) and \(n\ge26\), there is a selector or \(\beta\ge9\).
* If \(\Delta\le9\) and \(n\ge37\), there is a selector or \(\beta\ge10\): here \(s=8\), \(|U|\ge n-33\), and four vertices of a \(K_4\)-free graph contain a nonadjacent pair.
* Consequently all \(K_4\)-free graphs of order 40 or 41 with edge triangle multiplicity at most three satisfy #151. Here \(H(n)\le10\): [\(R(3,10)\ge40\)](https://arxiv.org/abs/2401.00392), and adjoining a disjoint \(K_2\) to a triangle-free witness gives \(R(3,11)\ge R(3,10)+2\). If \(\Delta\ge10\) a neighborhood already suffices.

The bipartite link is a common seam operation with [Euclid's signed-edge argument](https://github.com/eliottcassidy2000/math/blob/6b34cfb0427fa4e02e25a2927124fa9c34e5d063/05-knowledge/results/euclid_erdos151_signed_edge_defect_degree9_ramsey_core_20261212.md). The difference is what happens when no such seam is found: here one turns the obstructing link directly into a large free set rather than ruling out the saturated graph by a finite classification. The known broader small-order result should not be attributed to this argument.

## Tiny exact replay

The sole small graph fact is proved in §2; the replay certifies it directly and checks the threshold arithmetic. Paste into any JS console:

~~~js
let labelled=0, nonbipartite=0;
for(const n of [2,4,6]){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let m=0;m<(1<<E.length);m++){
  const a=Array(n).fill(0);
  E.forEach(([x,y],k)=>{if((m>>k)&1){a[x]|=1<<y;a[y]|=1<<x;}});
  const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
  if(a.some(x=>pop(x)!==3))continue;
  if(E.some(([x,y])=>((a[x]>>y)&1)&&(a[x]&a[y])))continue;
  labelled++;
  let bi=false;
  for(let t=0;t<(1<<n);t++)
   if(E.every(([x,y])=>!((a[x]>>y)&1)||(((t>>x)^(t>>y))&1)))bi=true;
  if(!bi)nonbipartite++;
 }
}
if(labelled!==10||nonbipartite!==0||
   26-1-8*(8-5)!==1||37-1-8*(9-5)!==4)throw Error("replay");
console.log({labelled,nonbipartite});
~~~
