# Exact two-erasure generator capacity through six tournament layers

Continue the [circulation erasure test](./nemenyi-recaman-tournament-packed-layers-one-erasure.md) and the [four-layer two-erasure calculation](./riemann-recaman-packed-layers-two-erasure-k4-exact.md). The host is the complete layer graph, one reversed perfect matching per pair, with shifts in an elementary abelian odd-prime group. Generator recovery is required from the cross-layer matchings alone after restoring any two missing matchings to the forward orientation.

| Layers | Exact maximum translation rank |
|---|---|
| 4 | 0 at p=3; 1 at p>=5 |
| 5 | 3 at p=3,5,7; 4 at p>=11 |
| 6 | 6 at p=3; 7 at p=5,7,11,13; 8 at p>=17 |
| 7 | 11 at p=3 |
| 8 | 17 at p=3 |

The last two lines are ternary only. This does not claim other entries are unattainable at larger layer counts.

## Common upper bound

Let U be the F_p cycle space of K_h and b=dim U=binom(h-1,2). By the earlier erasure test, if N is the kernel of the transmitted map on U, then every pair of coordinate functionals on N must be linearly independent. Indeed each pair is independent on U, since deleting two edges still leaves a connected graph. Therefore if s=dim N, the binom(h,2) edge functionals are distinct projective points in a space of dimension s. There are at most (p^s-1)/(p-1) such points. Thus d<=b-s_min, where s_min is the smallest s meeting that bound. It gives all upper bounds in the table. For the four-layer lower bound use the independent face-value proof linked above.

## Lower bounds, including the unbounded prime ranges

Supply s independent circulations, listed as an s-vector on each oriented edge. It suffices to check that all vectors are nonzero and no two are proportional. Then their row span N has dimension s and the quotient U/N supplies the desired shift labels.

The appendix lists the leaf-edge vectors for 41 parameter choices, and reconstructs the star edges by divergence. In each case I checked row rank s and all pairs for a nonzero two-by-two minor: 3,903 pair checks. The rounding points in the table come from the explicit witnesses, not from assuming the projective bound is always attainable.

For the remaining large primes choose two independent trials uniformly in U. For one edge pair the two evaluation columns are independent uniform vectors in F_p^2 before testing rank, because evaluation onto those two edges is surjective. The probability that they are dependent is $1-(1-p^{-2})(1-p^{-1})$. A union bound over the edge pairs is strictly below 1 when h=5 and p>=47, or h=6 and p>=107. In particular there is a trial where every pair is independent, which also forces the two trial rows to be independent. Together with the finite rows this proves every prime range stated for h=5 and h=6.

As in the one-erasure construction, the initial degrees of consecutive layers differ by |K|-2. Each erased matching lowers a consecutive gap by at most one, so the order stays intrinsic for |K|>=5. The construction is finite; rebuilding the marked normalizer lane remains external.

## Witness data

Each row has h, p, s, d, and V. Orient edges from smaller to larger layer. V lists the vectors on pairs of leaves 1<=i<j<h in lexicographic order. At a leaf i let S_i be its outgoing leaf sum minus its incoming leaf sum, and put S_i on the edge 0→i. This balances every leaf and automatically balances the root. The verifier needs only to check that the V rows span F_p^s and that no pair in the completed list has all its two-by-two minors zero.

```jsonl
{"h":5,"p":3,"s":3,"d":3,"V":[[2,2,0],[2,2,2],[0,1,1],[0,0,2],[2,1,2],[0,1,0]]}
{"h":5,"p":5,"s":3,"d":3,"V":[[2,4,4],[2,0,3],[4,3,0],[3,3,1],[4,4,2],[4,0,3]]}
{"h":5,"p":7,"s":3,"d":3,"V":[[6,2,6],[6,1,4],[5,0,4],[3,1,2],[0,3,3],[2,2,1]]}
{"h":5,"p":11,"s":2,"d":4,"V":[[9,0],[7,10],[0,4],[1,6],[3,3],[10,1]]}
{"h":5,"p":13,"s":2,"d":4,"V":[[4,10],[6,8],[10,3],[7,7],[7,3],[8,3]]}
{"h":5,"p":17,"s":2,"d":4,"V":[[6,6],[4,11],[6,4],[0,16],[1,8],[2,4]]}
{"h":5,"p":19,"s":2,"d":4,"V":[[4,12],[10,1],[4,15],[8,1],[17,5],[18,5]]}
{"h":5,"p":23,"s":2,"d":4,"V":[[2,4],[19,19],[12,3],[0,5],[12,0],[2,21]]}
{"h":5,"p":29,"s":2,"d":4,"V":[[26,6],[14,5],[20,11],[19,28],[10,15],[9,6]]}
{"h":5,"p":31,"s":2,"d":4,"V":[[15,23],[30,27],[17,30],[1,26],[21,9],[1,23]]}
{"h":5,"p":37,"s":2,"d":4,"V":[[9,14],[13,13],[21,24],[25,30],[29,21],[3,4]]}
{"h":5,"p":41,"s":2,"d":4,"V":[[20,19],[21,0],[36,29],[23,14],[4,32],[20,8]]}
{"h":5,"p":43,"s":2,"d":4,"V":[[25,22],[15,17],[41,4],[15,41],[4,8],[0,13]]}
{"h":6,"p":3,"s":4,"d":6,"V":[[2,0,2,0],[1,0,2,2],[1,1,2,1],[2,2,2,0],[2,2,2,2],[0,0,2,1],[1,0,2,0],[2,0,2,1],[1,1,0,2],[2,0,0,2]]}
{"h":6,"p":5,"s":3,"d":7,"V":[[4,0,4],[1,2,4],[1,4,3],[0,2,0],[2,3,2],[3,3,3],[1,3,3],[3,4,2],[1,4,4],[3,3,1]]}
{"h":6,"p":7,"s":3,"d":7,"V":[[4,4,0],[0,1,5],[2,6,4],[0,4,5],[5,2,5],[6,0,6],[4,5,2],[6,6,2],[5,2,2],[6,0,5]]}
{"h":6,"p":11,"s":3,"d":7,"V":[[7,3,2],[5,0,7],[5,1,8],[10,3,7],[3,1,2],[7,2,7],[8,3,0],[7,0,7],[7,8,7],[7,4,2]]}
{"h":6,"p":13,"s":3,"d":7,"V":[[0,11,7],[1,1,9],[7,6,5],[9,5,7],[8,0,5],[11,7,3],[1,4,3],[4,6,7],[11,7,2],[3,10,8]]}
{"h":6,"p":17,"s":2,"d":8,"V":[[0,2],[4,16],[13,3],[12,13],[8,14],[3,13],[13,2],[5,10],[9,13],[7,13]]}
{"h":6,"p":19,"s":2,"d":8,"V":[[9,5],[2,15],[16,8],[2,3],[12,5],[4,12],[4,9],[17,6],[0,17],[4,15]]}
{"h":6,"p":23,"s":2,"d":8,"V":[[7,7],[17,9],[10,1],[18,3],[12,11],[10,7],[11,16],[5,13],[8,6],[3,0]]}
{"h":6,"p":29,"s":2,"d":8,"V":[[5,3],[28,20],[22,22],[6,20],[9,20],[18,22],[24,16],[12,26],[11,21],[23,28]]}
{"h":6,"p":31,"s":2,"d":8,"V":[[26,0],[13,26],[9,27],[25,4],[15,3],[20,1],[5,19],[0,17],[22,1],[15,25]]}
{"h":6,"p":37,"s":2,"d":8,"V":[[34,7],[19,2],[15,36],[3,15],[24,34],[17,35],[8,7],[0,33],[26,31],[27,14]]}
{"h":6,"p":41,"s":2,"d":8,"V":[[5,25],[32,11],[17,40],[4,29],[23,11],[23,2],[19,24],[12,31],[3,4],[22,13]]}
{"h":6,"p":43,"s":2,"d":8,"V":[[0,28],[14,40],[24,35],[42,35],[6,1],[27,12],[20,39],[18,24],[18,25],[4,31]]}
{"h":7,"p":3,"s":4,"d":11,"V":[[0,0,1,0],[2,0,0,1],[1,0,1,1],[1,0,2,1],[1,1,2,0],[1,2,0,2],[0,1,2,2],[1,2,0,1],[0,0,1,1],[2,0,2,0],[2,1,1,0],[2,0,0,0],[0,1,0,1],[1,0,1,2],[0,1,1,1]]}
{"h":8,"p":3,"s":4,"d":17,"V":[[0,0,2,2],[1,1,1,1],[0,0,1,2],[0,1,1,2],[0,1,2,0],[1,2,0,1],[1,1,0,1],[1,1,2,2],[1,0,2,2],[2,1,1,2],[2,0,0,0],[2,2,2,1],[2,1,1,1],[0,2,0,2],[1,0,2,1],[2,0,1,0],[2,1,2,0],[2,1,0,0],[0,0,0,1],[1,0,0,1],[2,1,0,1]]}
{"h":6,"p":47,"s":2,"d":8,"V":[[5,11],[42,12],[36,11],[5,12],[24,5],[26,18],[41,31],[23,2],[11,35],[32,17]]}
{"h":6,"p":53,"s":2,"d":8,"V":[[41,36],[51,1],[0,30],[8,3],[47,31],[31,6],[21,10],[9,24],[40,26],[12,33]]}
{"h":6,"p":59,"s":2,"d":8,"V":[[35,49],[8,34],[12,19],[58,33],[41,36],[46,8],[6,33],[19,0],[32,13],[22,51]]}
{"h":6,"p":61,"s":2,"d":8,"V":[[43,30],[42,21],[12,47],[34,38],[29,21],[44,33],[31,41],[27,31],[32,13],[12,31]]}
{"h":6,"p":67,"s":2,"d":8,"V":[[56,1],[46,6],[37,58],[3,61],[62,15],[47,25],[59,45],[18,55],[0,10],[60,38]]}
{"h":6,"p":71,"s":2,"d":8,"V":[[37,36],[44,21],[4,39],[12,13],[2,3],[63,31],[56,63],[51,65],[17,62],[18,39]]}
{"h":6,"p":73,"s":2,"d":8,"V":[[66,72],[1,43],[55,41],[52,8],[7,30],[24,7],[28,54],[10,37],[38,41],[22,29]]}
{"h":6,"p":79,"s":2,"d":8,"V":[[70,67],[7,17],[47,78],[9,74],[59,35],[67,57],[10,46],[70,21],[26,3],[56,69]]}
{"h":6,"p":83,"s":2,"d":8,"V":[[31,79],[31,0],[30,37],[75,57],[57,79],[24,50],[18,27],[43,61],[36,74],[51,73]]}
{"h":6,"p":89,"s":2,"d":8,"V":[[11,25],[28,11],[67,19],[63,58],[40,13],[32,21],[61,72],[4,18],[73,84],[27,32]]}
{"h":6,"p":97,"s":2,"d":8,"V":[[29,68],[80,44],[82,27],[62,95],[20,13],[73,55],[0,12],[93,45],[83,7],[17,22]]}
{"h":6,"p":101,"s":2,"d":8,"V":[[4,86],[23,83],[86,48],[3,8],[98,4],[57,24],[4,4],[76,41],[0,74],[61,47]]}
{"h":6,"p":103,"s":2,"d":8,"V":[[9,66],[96,51],[29,92],[39,100],[77,16],[86,5],[24,21],[91,3],[96,47],[6,79]]}
```
