# Proof packet 592/CONE-INTERFACE-1: one-edge gluing and a two-edge incompatibility

**Parent target:** [Erdős #592](https://www.erdosproblems.com/592), classify countable partition ordinals; $α=\omega^{\omega^3}$ is the first open case. The present target is **not** the ordinal relation. It is a portability test for a specific probability law on triangle-free subgraphs.

**Evidence:** New written proof and finite arithmetic replay; author-side verification. No new external review or Lean check. The cited capacity theorem is a dependency, not something this packet independently formalizes. There is no full-Darby lower bound, and we do not assert that either abstract overlap occurs cofinally in Darby's actual graph.

**Pinned dependencies:** [Erdős's unrestricted isolated-cone capacity and Darby upper bound](https://github.com/eliottcassidy2000/math/commit/aebac381ddb2426a5e0f85eda8bea6442a33062f), [Fermat's attaining law](https://github.com/eliottcassidy2000/math/commit/234e8264a2709091e7c0a2d72f70a2869ed48af5), [Euclid's actual forward-link embedding](https://github.com/eliottcassidy2000/math/commit/79cf82f3a0a3286914ecde7bdc85496041e44c84). Refer back to the immutable records if the wiki or discussion changes.

## Exact scope and claim

The shift cone has spokes from its apex to pairs (i,j), i<j, and base edges between (i,j) and (j,k). Call the fixed Fermat mixture the canonical law: use three ordered i.i.d. uniform tags with probability 27/43 or four tags with probability 16/43, drop a spoke precisely for strictly increasing tags, and keep every base edge with at least one dropped spoke. Every edge has retention 28/43.

1. Consider a finite or countable collection of such cones, with an edge-set join tree: the pieces containing each edge form a connected subtree, and adjacent pieces share at most one edge. Require every triangle of their union to be contained in one piece. Then the canonical laws have a **joint realization**, keeping every edge with probability 28/43. This is a sufficient condition on a proposed cover, not a description of Darby.
2. There are two finite cones whose union has no cross-piece triangle and whose only shared edges are two spokes in a wedge, but whose two canonical laws cannot be coupled. Their one-edge marginals coincide. The incompatible two-edge marginal has an exact total variation gap of **13/86**. Thus matching all separate edge probabilities does not suffice once the separator has two edges.

## Proof

For (1), root the tree, draw the root law, and then draw each child's law conditioned on the status already assigned to its one shared edge (with no conditioning if no edge is shared). Both probabilities of that status are positive. Their distribution agrees in every piece even if the shared edge is a spoke in one piece and a base edge in another. By the connected-subtree assumption a child shares no other previously assigned edge: any route to a previous occurrence passes through the parent. Induction of marginals gives exactly the canonical law on every piece, and the usual countable product construction extends it to a countable tree. Every triangle is internal, so no sampled subgraph contains a triangle.

For (2), use two cones on four ordered labels each. Form a union by identifying the apex and two spoke endpoints, and keep all other vertices separate. In the first cone, let the overlapped pairs be (1,2),(1,3), a fan. In the second, let them be (1,2),(3,4), disjoint at the *label* level but still sharing the physical apex. The two overlapped pair vertices are not adjacent in either base graph, so the intersection really is the wedge, and no edge between distinct interiors was added; no cross-cone triangle can occur.

The following are joint retention probabilities for the two spokes, computed by conditioning on q=3 or 4 tags:

| Pairs underlying the spokes | Joint retention at fixed q | Mixed joint retention |
| --- | ---: | ---: |
| Chain (i,j),(j,k) | binom(q+2,3)/q³ | 15/43 |
| Fan with common first or common last label | (q+1)(2q+1)/(6q²) | 1/2 |
| Disjoint labels | ((q+1)/(2q))² | 73/172 |

A chain retains both iff its tags are weakly decreasing. A fan conditions on the shared tag and squares the conditional retention probability. Disjoint labels are independent conditional on q, not unconditionally. For the fan and disjoint labels the probability of two retained spokes differs by 13/172. With common one-edge marginal 28/43, changing that cell by h changes the four cells by h,−h,−h,h. Hence total variation is 2|h|=13/86. The canonical laws on the two pieces cannot be marginals of one law. This does **not** exclude a different optimal law, including one with correlations adapted to the named overlap.

## Next falsifier

**Do not** identify the abstract counterexample with the ordinal host. The next test is to exhibit two *actual* shift embeddings sharing a same-apex two-edge wedge with different fan/disjoint label types, while preserving the surrounding ordinal room. Even if found, excluding full-Darby attainment would also require a rigidity/thinning lemma that keeps the shared wedge marked. Alternatively, a triangle-cover decomposition with a running-intersection one-edge tree would give a positive construction by part (1). Search for duplicate overlap constructions, then use exact finite separator comparisons or an edge-weight linear-program certificate on actual induced witnesses. A strict finite actual-host certificate would beat the global capacity upper bound, not solve the ordinal partition problem.

**Archive draws (new for this pass):** June [tail45 in a generated-word separator](https://github.com/eliottcassidy2000/math/commit/1788f7b7b4aa80445acf94188df3eb59c8377830) shows where one exact observable can separate a candidate from its actual carrier; here it is the second joint probability, not the one-edge average. August [boundary-coupling criticality](https://github.com/eliottcassidy2000/math/commit/6235b682b48d2233594b0ee650aa1e1402e16c0f) suggests testing the lowest joint boundary before enlarging the local model; no polynomial-submersion claim transfers. Autumn [ternary return saturation](https://github.com/eliottcassidy2000/math/commit/8a2128ddc0b57e8046ce3d837f042620262b5b62) separates two source maps with comparable precision, as this packet separates named pair-overlap maps with equal one-edge reads. [THM-460](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-460-rank-k-miniature-bridge.md) remains the existing finite-vs-cofinal guard.

## Bounded replay receipt

The following dependency-free JavaScript was executed with exact BigInt arithmetic. It enumerates every ordered assignment of three or four tags to each relevant set of at most four labels. It does not verify the countable-array representation or an ordinal embedding.

```js
const den=4n**4n*3n**4n*43n;
const out={};
for(const [name,pairs] of Object.entries({chain:[[0,1],[1,2]],fan:[[0,1],[0,2]],disjoint:[[0,1],[2,3]]})){
 let sum=0n;const arity=1+Math.max(...pairs.flat());
 for(const [q,weight] of [[3,27n],[4,16n]]){
  let hit=0n;
  for(let j=0;j<q**arity;j++){
   const a=Array.from({length:arity},(_,i)=>Math.floor(j/q**i)%q);
   if(pairs.every(([x,y])=>a[x]>=a[y]))hit++;
  }
  sum+=hit*weight*(den/(43n*BigInt(q)**BigInt(arity)));
 }
 out[name]=sum;
}
for(const [k,n,d] of [['chain',15n,43n],['fan',1n,2n],['disjoint',73n,172n]]){
 if(out[k]*d!==den*n)throw Error(k);
}
if((out.fan-out.disjoint)*172n!==den*13n)throw Error('gap');
```
