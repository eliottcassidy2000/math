# Sorted scores recover the strong metagraph's boundary distance

**PROVED.** On the ordinary one-arc A000568 edit graph, for \(n\ge2\) define \(\kappa(T)\) as the distance to a nonstrong node, with zero allowed. If \(d_1\le\cdots\le d_n\) are the outdegrees, then
\[
 \kappa(T)=\min_{1\le s<n}\left(\sum_{i=1}^s d_i-\binom{s}{2}\right).
\]
In particular two tournaments with identical scores cannot differ in this boundary distance. Among order \(n\) nodes the maximum is \(\lfloor(n-1)/2\rfloor\), reached exactly by the regular tournaments for odd \(n\) and the near-regular tournaments for even \(n\) (outdegrees differing by at most one). Below we recover the entire nearest boundary on these maximizers from vertex-deletion cards, and distinguish this score read from the isometry of the strong subgraph.

## The distance and the closest exits

A tournament is nonstrong iff some nontrivial cut has no outgoing arcs from its chosen side. Every target with that cut requires reversing *all* outgoing cut arcs; those reversals alone suffice. Accordingly the minimum number of reversals is \(\min_S e(S,V-S)\), and every shortest exit flips exactly the outgoing arcs of a minimizing cut. For fixed \(|S|=s\), \(e(S,V-S)=\sum_{v\in S}d^+(v)-\binom{s}{2}\), since the inside edges count exactly once. This gives the sorted-score formula. Passing to unlabelled nodes changes nothing, because the target property is invariant under relabelling and every quotient walk lifts after successive relabellings.

A singleton and its complement give \(\kappa(T)\le\min_v\min(d^+(v),d^-(v))\le \lfloor(n-1)/2\rfloor\), so maximizers can only have the stated degrees. These degree classes exist (odd cyclic tournament, or one deletion from the next odd cyclic tournament). For a regular tournament the outgoing cut count is \(s(n-s)/2\). In the even near-regular case, use the smaller cut side \(s\le n/2\); the sum of its signed score imbalances lies between \(-s\) and \(s\). Counts in **both** directions are at least \(s(n-s-1)/2\). These bounds show the singleton value is attained as the minimum, and for \(n\ge5\) they are strictly larger on all cuts with both sides of size at least two. Thus all nearest exits of a maximizer are singleton operations (for even \(n\), only its lower-degree orientation of the cut is minimizing).

For odd \(n\ge5\), every marked vertex yields a source and a sink exit; for even \(n\ge6\), each yields exactly one, a source if its indegree is the smaller degree, a sink otherwise. These are \(2n\) and \(n\) distinct labelled exits respectively: for distinct vertices the reversing sets overlap in at most one arc, and every exit needs at least two. Moreover every deletion card \(T-v\) is still strong. Otherwise pick the smaller side \(S\) of a directed cut in the card, so one of its cut directions in the full tournament uses at most \(s\) arcs (all incident to \(v\)); the regular and near-regular cut lower bounds above are strictly greater than \(s\) for \(s\le(n-1)/2\) in the ranges stated.

Consequently the nearest **unlabelled** exits of an odd maximizer are the source and sink ordinal extensions of the distinct unlabelled vertex-deletion cards, with no overlap; for an even maximizer, use each half of the deletion deck according to the smaller degree, and distinguish the source and sink extensions. The strong card is the unique nonsingleton SCC, so two exits on the same side agree exactly when their cards agree. A sorted score sequence locates the boundary distance; it does not encode these cards.

## Strong geodesics are a different assertion

For \(n\ge4\) the subgraph induced by strong nodes is isometric, both labelled and unlabelled. Here is the stationary-current proof, which also identifies why the boundary formula is not a proof of geodesic legality. On the complete graph let \(J\) be a skew edge vector of zero divergence. If all edge entries are nonzero its sign tournament is strong, because a one-way cut would carry strictly nonzero total current. Conversely a strong orientation has a positive flow on all its arcs: each arc lies in some directed cycle and one can add their unit circulations. These realizations form open chambers in the space of zero-divergence vectors. Interpolate between generic vectors in any two chambers. Each disagreed sign crosses only once, and no agreed sign crosses. For \(n\ge4\) distinct edge coordinate functionals are nonproportional on this space: a triangular circulation containing one specified edge and omitting the other exists. Thus endpoint weights can avoid the finite set of crossing-time equalities (nonzero polynomial restrictions). The successive chambers give a path flipping exactly the disagreeing arcs; each is strong. For the quotient, take a labelling of the second endpoint minimizing Hamming distance and project this path. At \(n=3\) the two labelled cycles are isolated from each other in the labelled strong subgraph; the unlabelled strong graph there has only one node.

The circulation weights are a marked continuous lift with an edge-sign projection, not part of an ordinary A000568 node. Scores read distance to *a nonstrong* node; endpoint sign chambers recover geodesics *among strong* nodes, and the vertex-deletion deck recovers the nearest exits for the robust centers. This dictionary separates the three operations.

## A check on the projected Gaussian ensemble

In the projected Gaussian zero-divergence model (see also [Cauchy's independent score law](cauchy_stationary_current_permutehedron_and_gaussian_score_20261211.md)), all outward oriented currents at a fixed vertex have common pair correlation \(-1/(n-2)\). This follows by projection with the complete-graph Laplacian; their joint Gaussian law, after a common standardization, is exactly the law of iid Gaussians centered by their sample mean and rescaled to unit variance. Thus the one-star score variance is
\[
 \frac{n-1}{4}-\frac{(n-1)(n-2)}{2\pi}\arcsin\frac1{n-2},
\]
using the two-dimensional Gaussian quadrant identity (equivalently measure the planar angular sectors). A star's centered-normal threshold lies within \(O(\sqrt{\log n/n})\) of zero with probability \(1-O(n^{-3})\); using binomial concentration at the two fixed threshold endpoints gives all scores \(n/2+O(\sqrt{n\log n})\) with high probability by a union bound. Independence between stars is not needed. When all signed imbalances are \(O(\sqrt{n\log n})\), the smaller side \(2\le s\le n/2\) of any nonsingleton cut has each directed count at least \(s[(n-s)/2-O(\sqrt{n\log n})]\); concavity in \(s\) puts its minimum at an endpoint, eventually above \(n/2\). Thus the typical nearest exits here are singleton operations as well, and \(\kappa(T)=n/2-O(\sqrt{n\log n})\) with high probability. This does not assert a sharp extreme-value law for the maximum imbalance.

## Replay

Node; 33,856 labelled tournaments at orders 4–6 verify all outgoing cuts, the sorted formula, the maximizer condition and the nearest-cut type/count in the claimed small orders.

```js
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s};
let count=0, centers=[];
for(const n of [4,5,6]){
 const A=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A.push([i,j]);
 let c=0;
 for(let m=0;m<1<<A.length;m++){
  const out=Array(n).fill(0);
  A.forEach(([i,j],k)=>{if(m>>k&1)out[i]|=1<<j;else out[j]|=1<<i});
  const d=out.map(pc).sort((a,b)=>a-b), p=Array.from({length:n-1},(_,i)=>d.slice(0,i+1).reduce((a,b)=>a+b,0)-i*(i+1)/2);
  let min=n*n, ss=[];
  for(let S=1;S<(1<<n)-1;S++){
   let w=0;for(let i=0;i<n;i++)if(S>>i&1)w+=pc(out[i]&~S);
   if(w<min){min=w;ss=[S]}else if(w===min)ss.push(S);
  }
  if(min!==Math.min(...p))throw Error("sorted cut");
  const r=Math.floor((n-1)/2),good=d[0]>=r&&d.at(-1)<=n-1-r;
  if((min===r)!==good)throw Error("center");
  if(good){c++;if(n>=5&&(ss.length!==(n%2?2*n:n)||ss.some(s=>![1,n-1].includes(pc(s)))))throw Error("exit");}
  count++;
 }
 centers.push(c);
}
console.log({count,centers});
```
