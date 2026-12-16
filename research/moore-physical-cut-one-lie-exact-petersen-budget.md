# One bad physical edge report: tetrahedron and Petersen have different feedback prices

This extends the [hidden-scale one-lie bank](collatz-hidden-scale-adaptive-one-bit-error-exact-budget.md) and the [pentagon/Petersen pooled parity test](moore-cycle-to-petersen-one-fault-cut-checks.md). The [shared-edge erasure atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cut-codes/shared-edge-erasure-two-batch-exact-bmatching.md) prices a located erasure on singleton stars; here the report can be wrong at an unannounced position, and the rival can be **any nonempty cut**. No pooled parity counts as one physical edge read.

## Exact result

For G≥1 disjoint copies of a graph, the input is all zero or the edge incidence vector of one nontrivial vertex cut in exactly one copy. A query reads a named physical edge once. At most one returned bit is wrong. Decide the class, not the copy or cut.

| Graph | Fixed bank | Feedback |
|---|---:|---:|
| Triangle C3 or pentagon C5 | impossible | impossible |
| Tetrahedral graph K4 | 6G | 4G+2 |
| Petersen graph | 15G | 11G+1 |

On a cycle a singleton cut has just two ones. An identical transcript with one reported positive can occur starting from zero or that cut, even if every edge is read. Thus 3→5 at the level of odd cycles does **not** buy a correction: it is the cubic edge connectivity, not the length five, that changes feasibility. The dodecahedron-to-Petersen antipodal quotient is the geometry of the board, not a proof that faults before and after the quotient agree. A primitive Pythagorean triple can label the three triangle sides and its parent/three-child itinerary can label the four tetrahedral vertices; no premise about Pythagorean descent is used in the cut proof.

## Transcript rules

A fixed query set must meet every cut in at least three edges (otherwise the radius-one report sets intersect). In a cubic board every singleton cut forces all three edges in that star to be read. This suffices for K4 and Petersen: their edge connectivity is three (the replay below also verifies it for Petersen).

An all-zero history may terminate iff every queried spanning subgraph meets every cut at least twice. Equivalently, it is connected and has no bridge. Suppose exactly one positive edge e has been reported. In every other copy a connected queried spanning subgraph suffices, because a rival there has spent its lie on the false report in e's copy. In e's copy the queried set Q must meet cuts containing e in at least three edges, and cuts not containing e in at least one. These conditions are necessary and sufficient by the Hamming distances to a one-positive transcript. A second positive report immediately decides nonzero. Consequently a precomputed completion menu for each first positive is an adaptive strategy: if its replies are all zero then decide zero, otherwise decide nonzero. In the marked copy, if Q already meets all cuts twice, the one-positive test succeeds exactly when Q minus e also meets all cuts twice.

## K4

A four-edge all-zero certificate is a spanning square. On starting a copy, read four square edges until the first positive or completion. If there is a positive, finish the marked copy with all six edges, finish unvisited copies with three tree reads each, and stop on any second positive. The worst cost is at most 4G+2.

For the lower bound truncate the zero path at its first legal stopping time. It needs at least 4G reads. If it uses exactly 4G, the last edge e belongs to a square in its copy. Changing only the answer at e to one requires at least two extra reads: the two endpoint cuts each need a third edge, and their missing edges are distinct. If the zero path uses exactly 4G+1, changing the last answer to one must need at least one extra read. Otherwise, by the marked criterion, removing e would leave a legal all-zero certificate, contrary to the first stopping time. Longer zero paths already meet the claimed lower bound. This reasoning does not assume a blockwise query order.

## Petersen

A bridgeless connected spanning subgraph has at least ten edges. Equality would be a Hamilton cycle. In the outer-cycle, inner-star, and spoke presentation, a Hamilton cycle must use two or four spokes. With two, its spoke endpoints must be adjacent on both native five-cycles, impossible (indices differ by ±1 on the first and ±2 on the second). With four, rotate the missing spoke to index 0. The outer edges 01 and 04 and the inner edge 14 are forced, so with spokes 1 and 4 they already form a closed five-cycle. Thus at least eleven edges per copy are needed on the zero path. If that path takes exactly 11G, changing the last answer to one requires an extra read by the first stopping time argument; longer paths already cost 11G+1.

For the upper bound, the eleven-entry order and completion menus below work in a single copy. On the all-zero path read its eleven edges; on the first positive use its menu. Proceed copy by copy before the first positive. Once there is a positive, the previous copies need no further work, the marked copy costs at most twelve total, and every later copy needs only nine tree edges. A positive anywhere among these additional reads terminates immediately. For a first positive in copy j the cost is at most 11(j−1)+12+9(G−j)≤11G+1. The zero case costs 11G.

## Short exact replay

Edges are listed as outer, spoke, inner in each index. Each menu row gives the next zero-path edge and the edges to add if this is the first positive. The replay makes 6,643 cut tests, using one representative for each cut up to complement. The exact budgets need no search over many copies.

```js
const P = Array.from({length:5}, (_,i) =>
  [[i,(i+1)%5],[i,5+i],[5+i,5+(i+2)%5]]).flat();
const menu = [[0,[1,2,3,4,5,7,8,9,10,12]],[1,[2,4,5,6,7,8,9,11,12]],[2,[3,4,7,8,9,10,11,13]],[3,[4,5,6,7,8,9,10]],[4,[5,6,8,9,10,14]],[5,[9,10,11,13,14]],[6,[7,8,9,10,12]],[9,[10,12,13,14]],[8,[7,13,14]],[13,[12,14]],[10,[11]]];
const cuts = Array.from({length:511}, (_,i) => {
  const s = i+1;
  return P.map(([u,v]) => ((s>>u)^(s>>v))&1);
});
const prefix = [];
let checks=0;
for (const [e,extra] of menu) {
  prefix.push(e);
  const Q = prefix.concat(extra);
  if (new Set(Q).size !== Q.length || Q.length>12) throw Error("menu");
  for (const c of cuts) {
    const count = Q.reduce((r,i) => r+c[i],0);
    if (count < (c[e] ? 3 : 1)) throw Error("marked cut");
    checks++;
  }
}
for (const c of cuts) {
  if (c.reduce((r,b,i)=>r+b,0)<3) throw Error("Petersen connectivity");
  if (prefix.reduce((r,i)=>r+c[i],0)<2) throw Error("zero-path cut");
  checks+=2;
}
console.log(checks); // 6643
```

## What would transfer?

For a general connected graph, the all-zero path costs at least the size of a smallest spanning 2-edge-connected subgraph per copy. Repair after a first positive asks for a *connected* probe graph in which the marked endpoints remain 2-edge-connected after the marked edge is removed. This distinction is the graph version of the [terminal residual-profile distinction](collatz-threshold-class-leaf-exact-residual-profile-inverse.md): one truthful-looking bit can constrain where the single error was spent without revealing the whole input. These are graph-cut budgets, not an improved budget on the literal Collatz multiplication-table cells, a Collatz proof, or evidence resolving existence of a degree-57 Moore graph.
