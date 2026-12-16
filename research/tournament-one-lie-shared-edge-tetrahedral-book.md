# Tetrahedra sharing an edge: an exact one-lie budget

This extends the [articulation gluing result](https://github.com/eliottcassidy2000/abstract-structures/blob/3965d5568d3fddbc349e45c4988e59e1441c85b4/concepts/cut-codes/one-lie-articulation-gluing-shared-merger-bands.md) to a shared pair rather than a shared vertex. Use the [single-board cut test](https://github.com/eliottcassidy2000/math/blob/27d5443326e42f73b3470b38a98ba743d4d6f53b/research/tournament-cut-one-lie-clock-petersen-adaptive-budget.md): each arc reports a relative frame XOR, at most one wrong report, no edge repeated, decide all equal versus nonconstant. No path-count or Collatz conclusion is assumed.

Take k copies of K4 sharing u,v and no other vertices. Each page i has interior vertices a_i,b_i and the three-edge path u-a_i-b_i-v. For k≥3 the exact fixed and adaptive costs are **5k and 3k+1**. They are unchanged if uv is unavailable. For k=2 the costs are 10 and 8, with or without uv; the adaptive value follows from the exact finite recursion below. For k=1 and uv available both costs are six.

**Fixed.** Private vertices have degree exactly three, so every edge incident to them must be read. Those 5k edges suffice for k≥2: separating the poles crosses at least two edges in every page. With the poles together, any nontrivial cut splits at least one page and crosses at least three edges within it.

**Adaptive lower bound.** On the all-zero branch, each private vertex needs degree at least two. This requires at least three physical reads per page. If the budget is 3k then each page reads its middle edge and one spoke at each private vertex, and uv is not queried. The last edge touches a private vertex of queried degree two. Change its answer to one: both the null and the singleton cut at that private vertex still fit, using one lie each. There is no further read.

**Adaptive upper bound for k≥3.** Start by querying every middle edge a_i b_i. If one gives the first one, finish with all four spokes of that page, and a middle edge and one spoke on every other page (do not repeat an edge). Conditional on no second one, the zero-read graph is connected and has two edge-disjoint routes around the flagged middle edge. The branch uses at most 2k+3 reads. If all middle edges read zero, query the two path spokes on every page. As always, a second one settles the test immediately. With one one on a spoke, the path parities are zero except on the flagged page. All true path parities equal x_u XOR x_v, so k≥3 forces that common parity to be zero. A nonzero cut would therefore have two genuine breaks on the flagged path, with one hidden by the lie; the null spends the lie on the reported one instead. Query the unused chord from the interior endpoint of the flagged spoke to the opposite pole. It covers both possible positions of the missing break because its path uses exactly the two other edges. This is at most 3k+1, since 2k+3≤3k+1. On the all-zero branch, any true cut would have at least two breaks in the union of the paths; their union is connected and bridgeless.

The 2→3 page threshold is literal: two separate simple paths leave a parity tie, three resolve it with no duplicated read. Sharing the full marked pair drops the cost compared with gluing the same k tetrahedra only at an articulation (4k+2 adaptive, 6k fixed). This saves k+1 adaptive reads for k≥3; neither calculation needs a chosen orientation of the common edge.

Replay k=1,2,3 by adding this to the linked single-board code:
```js
for(let k=1;k<=3;k++){
 const E=[[0,1]];
 for(let i=0;i<k;i++){
  const a=2+2*i,b=a+1; E.push([0,a],[0,b],[1,a],[1,b],[a,b]);
 }
 const val=[solve(2+2*k,E)[0],solve(2+2*k,E.slice(1))[0]];
 if(String(val)!==["6,200","8,8","10,10"][k-1])throw Error(val);
}
```
