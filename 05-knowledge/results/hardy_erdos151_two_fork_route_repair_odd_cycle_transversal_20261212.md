# Identical two-fork route repair is odd-cycle transversal

[Euler's 13-vertex, 17-triangle example and its 19-vertex pentagon extension](https://github.com/eliottcassidy2000/math/blob/c2b40b151539f6f138c310c9094f8565d0d90178/05-knowledge/results/euler_erdos151_theta_majority_and_unbounded_odd_route_obstructions_20261212.md) use two forks with the same collision graph. Each fork chooses a vertex cover of its port graph, and each constrained route forbids its port being selected on both sides.

**Exact repair rule for the abstract port model.** Allow any finite simple graph G as the common collision graph, and let U be the set of routes made unconstrained. Compatible covers exist iff G−U is bipartite. With nonnegative route prices, the exact minimum repair price is the minimum weight of a set meeting every odd cycle of G. This is not a minimum edge recoloring theorem for the physical boards: one physical switch can change multiple projected constraints.

If covers A,B are compatible, their restrictions to G−U are disjoint covers. An edge of G−U needs an endpoint in each, so its two endpoints belong to different covers. Uncovered vertices are isolated and may be assigned arbitrarily. Conversely choose the two sides of a bipartition, adding U to both covers. These cover G and intersect only on unconstrained routes. A repair works exactly when it removes all odd cycles.

It follows that the inclusion-minimal sets of route constraints that still fail are **exactly induced odd-cycle vertex sets** in the common collision graph. Necessity: a nonbipartite induced subgraph contains a shortest odd cycle, which has no chord (a chord splits it into one shorter odd cycle and one even cycle). Sufficiency: removing any vertex of an induced odd cycle leaves a path. The full obstruction family is thus a hypergraph of marked port sets, not just its size histogram. Two triangles sharing a port have a one-route repair, while two disjoint triangles need two, even though both lists of shortest failure sizes are (3,3).

## Archive scout and follow-up

* [June's 13-free-coordinate term in the Lonely Runner singular series](https://github.com/eliottcassidy2000/math/blob/30e345e2e0ffd69fbe6a1e02b4ef4265e5e9cbaa/01-canon/theorems/THM-501-the-lrc-singular-series.md) separates the independent contribution (6/7)^13 from relation-lattice corrections. In the fork problem, independent pricing of the routes misses precisely their shared odd cycles. This is a comparison of proof strategy, not a formula for the singular series.
* [March's order-19 Paley extremality counterexample](https://github.com/eliottcassidy2000/math/commit/8f9c13b8ff50fd0072f68cd594785d09978f2919) is an unrelated 19: stronger Hamilton counts were found outside the obvious symmetric candidate. Here the 19-site pentagon's symmetry does not force the optimum repair; weighting the routes can pick any one of its five ports. A next numerical test should include overlapping nonsymmetric port cycles, rather than testing only single cycles.

## Exact replay (Node.js)

All graph/repair-set pairs on one through five labeled ports, comparing literal cover pairs with bipartitions.
```js
let checks=0;
for(let n=1;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push((1<<i)|(1<<j));
 const all=(1<<n)-1;
 for(let g=0;g<(1<<E.length);g++){
  const F=E.filter((_,i)=>g>>i&1), covers=[];
  for(let X=0;X<=all;X++)if(F.every(e=>e&X))covers.push(X);
  for(let U=0;U<=all;U++){
   const literal=covers.some(A=>covers.some(B=>!(A&B&(all^U))));
   const H=F.filter(e=>!(e&U));let b=false;
   for(let X=0;X<=all&&!b;X++)b=H.every(e=>(e&X)!==0&&(e&X)!==e);
   if(literal!==b)throw Error('repair');checks++;
  }
 }
}
if(checks!==33866)throw Error(checks);console.log(checks);
```
