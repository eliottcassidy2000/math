# Erdős #151: ordered link-frustration forest, with unbounded page sizes

This gives a new selector criterion that never asks how many triangles contain a graph edge. It is complementary to the heavy/light Hall-Pfaffian and signed phase-bank results. It addresses the actual vertex ordering rather than the triangle-incidence matching.

## Exact ordered selector
Order vertices 1,...,n. For every v, choose a reference binary coloring b_v on its later neighbors, not necessarily proper for their induced link L_v. Partition those later-neighbor ports into named groups (for instance connected components of L_v). Each group has an independent complement phase z_(v,G). Every edge v<w receives the color b_v(w) xor z_(v,G(w)); this assigns each physical edge exactly once.

For a triangle v<w<x:
- if w,x belong to the same group at v and b_v(w) != b_v(x), the triangle is already satisfied;
- if they belong to the same group and have equal bits, force the third edge wx opposite, i.e.
  z_(v,G) xor z_(w,G_w(x)) = 1 xor b_v(w) xor b_w(x).
This is a signed constraint directed from the earlier vertex's group to the later vertex's group. Use groups so every edge of the forward link lies within a group (the connected components suffice), so no triangle has its first two edges in different independent groups.

This yields an exact compatibility test for the chosen reference local colorings: contract duplicate identical equations; opposite duplicates are inconsistent. A legal complement phase assignment exists iff the undirected equation graph has zero XOR gain on every fundamental cycle. If it exists, all triangles are nonmonochromatic. Color graph edges in no triangle red; then the red graph is triangle-free and its independent set of size H(n) is safe in the ambient graph. No clique number restriction.

## New unbounded-use sufficient class
Suppose there exists an ordering such that every connected component of every forward link is bipartite after deleting at most ONE edge. Pick that edge (if needed), two-color the residual link, and use its original connected component as one phase group. At most one local triangle per group is bad; thus each phase has at most one outgoing constraint. All arcs point strictly forward in vertex order. Their undirected graph is a forest: an undirected cycle in a graph of outdegree<=1 would give every cycle vertex exactly one outgoing arc on the cycle, hence a directed cycle, contradicting the order. Therefore arbitrary gains are satisfiable. This includes forward links with many disjoint odd cycles (one per component) and arbitrary numbers of triangle pages elsewhere.

A hereditary sufficient formulation: every nonempty induced subgraph has a vertex whose link components are bipartite after deleting at most one edge each. Greedy peel produces the ordering. This condition is hereditary at that vertex (removing vertices of a link cannot increase its edge bipartization requirement; one old exceptional edge can survive in at most one new component), so any eligible vertex may safely be removed. For each link, try deleting zero or one edge in each connected component and test bipartiteness. Thus the entire certificate is recognizable and constructive in polynomial time; no need to solve general minimum edge bipartization.

More flexible: allow more than one bad link edge at a group if they generate the SAME later phase and SAME equation gain, or if the complete resulting equation graph is balanced. This keeps actual marked third-edge ports, rather than an aggregate count of local odd cycles.

## Relation to other targets
The zero-bad case is the classical bipartite-neighborhood deletion extension (ordinary graph triangles with least vertex read from its two local ports). The one-defect-per-component case is the cycle-space refinement. It differs from the heavy-link graph: here vertices rather than triangle pages choose which two sides of a triangle to compare, and one edge is never double-owned. That ordering converts an arbitrary sign into a forest equation without forcing two contradictory choices at the same port. It can handle arbitrary page counts, e.g. thick odd wheels with arbitrarily many private book pages: peel page apexes first (their links are K2), then the wheel center has the odd cycle as forward link, so one frustrated edge is allowed. Thickening or overlapping the books is legal whenever the explicit forward-link condition survives, not just if the spine graph is bipartite.

This is a sufficient structural class, not unrestricted #151. A graph all of whose vertices in a remaining induced subgraph have a link component requiring two or more deleted edges is outside the greedy one-defect class; the exact balanced signed equation test may still solve it.

## Exact finite link bracket
Enumerating all labeled triangle-free links gives at order 7, 103237 bipartite, 30264 requiring one edge deletion. At order 8: 2922446 bipartite, 1719504 requiring one edge deletion, 40320 requiring two. The smallest two-defect link has ten edges. Thus the theorem recovers the known 7-degenerate K4-free selector class via a different, explicit ordered forest algorithm; order eight is a genuine local threshold, not proof that an eight-degenerate host fails. Kaczynski's tight Hall leaf criterion supplies a complementary exit: bipartite links cover its high-page local configurations, while the forest phase accepts a single odd defect in each connected component.

Replay (complete enumeration; may require several minutes):
```js

// Replay in JS. Generate triangle-free labeled graphs by adding an
// independent subset of old vertices as the next vertex's neighborhood.
let L=[[]];
for(let n=0;n<8;n++){
  let next=[], hist={};
  for(let A of L)for(let s=0;s<(1<<n);s++){
    let ok=true;for(let i=0;i<n;i++)if((s>>i&1)&&(A[i]&s)){ok=false;break}
    if(!ok)continue;
    let B=A.map((a,i)=>a|((s>>i&1)<<n)).concat(s);
    if(n<7)next.push(B);
    if(n>=6){
      let m=B.reduce((r,a)=>r+pop(a),0)/2,best=0;
      for(let t=0;t<(1<<n);t++){
        let cut=0;for(let j=0;j<=n;j++)if(t>>j&1)cut+=pop(B[j]&~t);
        best=Math.max(best,cut)
      }
      let d=m-best;hist[d]=(hist[d]||0)+1;
    }
  }
  if(n>=6)console.log(n+1,hist);
  L=next;
}
function pop(x){let p=0;while(x>0){x&=x-1;p++}return p}
```
