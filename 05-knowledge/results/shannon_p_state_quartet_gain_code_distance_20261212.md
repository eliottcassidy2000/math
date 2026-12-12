
# Noisy quartet cuts with multiplicative gain: distance without a global ambiguity

The [unweighted quartet cut program](https://github.com/eliottcassidy2000/math/commit/a37cddae567c1d4fb52d44c56f93f569ce6df614) protects a relative comparison register. Here is a **different p-state linear read model**: put one arbitrary field value x_v on each comparison vertex v of the line graph L(K_n), and allow a local probe x_u−g_e x_v across adjacent comparisons (which share an underlying label), with a chosen nonzero gain g_e in F_q. This is not a claim that the existing ± Pfaffian probes implement arbitrary field gains.

## Exact cut plus cycle formula

For any selected gain graph G on N comparison vertices and S⊆V, let b_g(S) be the least number of edges to delete inside G[S] so that every remaining oriented cycle has gain product one (reversing an edge inverts its gain). Then the minimum number of changed reports over nonzero register differences is exactly

    min over nonempty S of  |∂S| + b_g(S).

Indeed every boundary read changes, since exactly one of its inputs is nonzero. On the support, a zero report forces the ratio x_u/x_v=g_e. A set of such equations is simultaneously satisfiable with nonzero coordinates iff its cycle products are one: propagate on trees and check the remaining edges. Thus the second term is precisely the optimum number of internal disagreements. Equivalently, after any erased set the residual kernel dimension equals the number of balanced connected components, including isolated vertices. This replaces the pure cut formula with a cut *and* holonomy budget.

## Gain-upgrade theorem for optimal cut banks

If the underlying graph is d-edge-connected, a proper support already gives at least d changed reports. For full support one must ensure that deleting fewer than d edges cannot make the graph balanced. Let M be the number of probes and let Γ be the allowed multiplicative gain subgroup, of size h≥2. Use a spanning tree to gauge tree gains to one and record the M−N+1 fundamental-cycle products. A gain assignment supported on at most d−1 edges can give no more than

    Σ_(j=0)^(d−1) C(M,j)(h−1)^j

distinct cycle signatures. If this is less than h^(M−N+1), choose a missing signature and place it on the chords. If deletion of fewer than d edges made the graph balanced, one could gauge surviving edges to one, since the surviving graph is connected; its vertex gauges can be in Γ even if the underlying field assignment was larger, by propagating ratios along paths. Then the missing signature would have had a sparse representative, a contradiction. Enumerating all sparse signatures makes the construction explicit (polynomial for fixed d and fixed Γ).

In particular when M=ceil(dN/2), N≥128 and 3≤d≤N−1, the inequality always holds: M−N+1≥dN/6; the logarithm of the sparse count to base h is at most d(2 log₂ N+2)<dN/6, since M≤N². Thus **whenever the usual d-edge-connected minimum-size overlap bank exists, it can be reused without any extra read to recover all field coordinates, not just their differences**. The lower bound M≥ceil(dN/2) is still forced by single-coordinate changes. For odd q, even the two gains ±1 suffice in this large-bank range. For q=2 with nonzero coefficients on both inputs, all gains are one and there is always a global ambiguity.

## Low distances and a literal alphabet threshold

At distance one an absolute linear readout needs at least N rows by rank, attained by an unbalanced Hamilton cycle in L(K_n), n≥3. At distance two it needs at least N+1 rows: delete any one row and the remaining map must still have rank N. For n≥4 attain this with two vertex-disjoint unbalanced cycles joined by one bridge in the comparison graph. Deleting a cycle edge leaves the other unbalanced cycle in the same connected component; deleting the bridge leaves an unbalanced cycle in each component. To get these cycles, put the comparisons of the triangle on 1,2,3 in one, and all other comparisons in the other. The latter split into cliques by the larger endpoint j≥4; arrange the cliques cyclically, entering and exiting each through distinct lower labels in {1,2,3}, with the same lower label across an interface. A proper 3-coloring of the cyclic interfaces suffices, including two groups by using two different labels; with only one group use its clique cycle. A bridge is (1,2)–(1,4). The analogous clique order also gives the one-cycle construction for distance one.

A six-comparison triangular prism on four underlying labels shows why the gain alphabet can matter for a small given bank. Write the two triangles in orders matched by the three bridges, and gauge bridge gains to one. Over F_3 the prism has achievable distance exactly two, never three. If one triangle is balanced, fix its three reads. Align across the bridges. The other triangle has either ≤2 violations, or three; in the latter case flipping its one coordinate erases two violations at the cost of one bridge. If both triangles are unbalanced, the three paired equations differ at an even number of positions, zero or two. Under bridge alignment one can place the first triangle's sole violation at any position; choose one of the differing positions if there are two, leaving one violation in the second triangle too.

Over every q≥4 choose g with g²≠1, put gains (g,1,1) on one triangle and (1,g,g) on the matching three directed edges of the other. Both triangle products are nontrivial. A difference supported everywhere with at most two violations must have one violation per triangle and none on bridges. That would satisfy two equations on each triangle while corresponding ratios never satisfy both, impossible across only three positions. Every proper support already costs at least three across the prism's cut. Hence the same nine probes reach distance three over F_4 and above. This is a palette threshold on the prism, not a threshold for every six-vertex overlap graph.

This gives a finite gluing example: a connected overlap pattern can still carry one missing scalar, and a nontrivial cycle product removes it. Absorbing errors requires that the missing scalar cannot reappear after the relevant deletions. No arithmetic geometry over Spec Z follows solely from this readout.

## Replay

The script exhausts the six-coordinate alphabet at q=3,5,7 for the distance-two barbell and at q=5,7 for the prescribed prism. It also checks all 512 signings of the fixed prism over F_3.

```js

function minimum(N,G,signs,q){
 let d=G.length+1,examined=0;
 for(let m=1;m<q**N;m++){
  let a=m;const x=[];for(let i=0;i<N;i++){x.push(a%q);a=Math.floor(a/q);}
  const h=G.reduce((k,[u,v],i)=>k+Number((x[u]-signs[i]*x[v])%q!==0),0);
  d=Math.min(d,h);examined++;
 }
 return {d,examined};
}
const edges=[[1,2],[1,3],[2,3],[1,4],[2,4],[3,4]];
const adj=(i,j)=>edges[i].some(x=>edges[j].includes(x));
const cycle=[[0,1],[1,2],[2,0],[3,4],[4,5],[5,3],[0,3]];
if(cycle.some(([u,v])=>!adj(u,v)))throw Error("bad overlap");
for(const q of [3,5,7]){
 const s=[q-1,1,1,q-1,1,1,1], r=minimum(6,cycle,s,q);
 if(r.d!==2)throw Error("bad code");
 console.log(q,r);
}
const prism=cycle.concat([[1,5],[2,4]]);
let best=0, bank;
for(let z=0;z<2**prism.length;z++){
 const s=prism.map((_,i)=>z>>i&1?2:1), r=minimum(6,prism,s,3);
 if(r.d>best){best=r.d;bank=s;}
}
console.log({prism,best,bank});

for(const [q,g,ig] of [[5,2,3],[7,2,4]]){
 const s=[g,1,1,ig,ig,1,1,1,1],r=minimum(6,prism,s,q);
 if(r.d!==3)throw Error("wrong prism");console.log(q,r);
}

```
