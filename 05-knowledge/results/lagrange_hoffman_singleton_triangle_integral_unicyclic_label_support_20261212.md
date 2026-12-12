# Triangle assembly is integral on every unicyclic label component

The [three-label normality proof](https://github.com/eliottcassidy2000/math/commit/b878eaf0abc51909889a545efd0fc8e6d3cb8633) extends to arbitrarily many active physical edges. Form the **compatibility graph on the active labels**: two labels are compatible if their physical edges can lie in the same induced matching. If each connected component of this graph contains at most one cycle, every integral target in the actual nonnegative rational triangle cone has an integral nonnegative lift. Thus any positive-cone hole needs a component with at least two independent cycles in its physical-label compatibility graph. The statement is not an implication from the signed balances alone.

## Projection of an allowed switch cycle

The switch subgraph keeps exactly the active edge labels. Each adjacent pair of switch edges on a simple cycle has different labels, and no label can repeat two positions later: otherwise the middle switch would connect two states both containing the repeated physical edge and would have to retain that edge. Therefore the sequence of labels gives a closed nonbacktracking walk in the compatibility graph. Such a walk cannot use an edge off its unique cycle when the component is unicyclic, by pruning leaves, and on the unique cycle it must keep going in one direction.

The exact incidence refinement needed here is that **every compatible pair belongs to precisely one switch state in each parity half**. The replay below checks all 7,875 pairs; the full two-state co-incidence was previously obtained in the [edge Gram calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797068300982949?thread_ts=1797042152.319319&cid=C0CR5PHT4LR). Each successive pair of labels determines its cycle vertex given its parity. Thus the walk can go around at most twice, and when the label cycle is even it cannot go around twice, since that would revisit the same parity state. Hence every switch cycle is precisely a one-lap lift of an even label cycle or a two-lap lift of an odd one. Two lifts in a component cannot share an edge or vertex without coinciding: from a cycle vertex the label cycle prescribes the two incident cycle labels, and each prescribed label supplies just one possible switch. In particular the filtered switch graph has edge-disjoint cycles, even if they are joined by paths.

## Integrality of the lift

Fix integer masses at the two state charts. On each switch component, delete one edge per cycle to get a tree. If the component has a feasible real flow then its two sides have equal total demand, so the tree has an integer flow with these margins, possibly negative. Every real flow is obtained by varying the alternating flow on the edge-disjoint cycles. Edges off cycles are fixed, and nonnegativity on a cycle imposes a closed interval with integer endpoints on its single variable. These intervals are independent.

On an odd label cycle traversed twice, each label occurs once with each sign, so no physical-label total changes. On an even label cycle traversed once, the label-total change is the alternating ±1 vector of that cycle. For all its lifts, choose orientations so that they have the same alternating label vector. The integer target on any cycle label then prescribes an integer sum of the lift variables. A product of integer-ended intervals achieves every integer between the sum of their left endpoints and the sum of their right endpoints. Thus any real feasible sum also has an integer realization. Distinct compatibility components use disjoint labels, so the construction finishes independently in each. When the compatibility graph is a forest, all flows are unique whenever feasible.

## Replay of the parity refinement

Append the following to the [switch-and-parity data](https://github.com/eliottcassidy2000/math/commit/b878eaf0abc51909889a545efd0fc8e6d3cb8633) immediately after U and V are formed (A is the old compatibility array, em the state mask, and types the switch parity).
     
```js
let count=0;
for(let i=0;i<E.length;i++)for(let j=0;j<i;j++)if(A[i]>>BigInt(j)&1n){
  const ns=[0,0];
  for(let s=0;s<S.length;s++)
    if((em[s]>>BigInt(i)&1n)&&(em[s]>>BigInt(j)&1n))ns[types[s]]++;
  if(ns[0]!==1||ns[1]!==1)throw Error([i,j,ns]);
  count++;
}
if(count!==7875)throw Error(count);
```
