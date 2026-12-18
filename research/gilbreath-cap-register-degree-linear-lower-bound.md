# Explicit padding gives a linear-in-cap degree lower bound for the fold-register census

[Gauss’s all-cap theorem](https://github.com/eliottcassidy2000/math/blob/f58b362e34da3fa1efeee552cdc095f34803a71b/research/gilbreath-cap-limited-fold-register-all-length-census.md#every-fixed-cap-is-eventually-polynomial) shows the terminal/maximum/last-address register census N_c(n) is eventually polynomial, with degree at most c+1. An explicit word proves
```
floor(c/2)+2 ≤ degree N_c ≤ c+1    (c≥3).
```
In particular the degree does not stabilize while the cap grows. Also, the upper exponent c+1 is attained at every cap from 2 through 13 by short word certificates. The general upper equality is not proved here.

## A word with independent padding addresses

For c≥3, take the word c,(c−1),(c−1),(c−2),(c−2),…,1,1, and write m=floor(c/2). For each starting height x=0,…,m its largest height is c−x and its last address is 1+2x. Indeed the first gate gives c−x. For a later pair of equal gates a=c−j with j≤x, the state at the start of the pair is c−x, the intermediate height is x−j and the final height is c−x. All positive intermediate heights are at most x≤c−x. The last such pair has j=x, and the next gate, if any, yields 1. Subsequently all gates are ≤c−x−1, so the height cannot return to c−x. For x=0 the first gate is its last maximum. For a starting height x>m, the same computation shows every height after time zero is strictly less than x: for j≤x both c−x and x−j are less than x; after that all gates are smaller. This group has last address zero. After the full word every arrival is 0 or 1: when the descending gate drops from a+1 to a it maps [0,a+1] into [0,a], and the second equal gate preserves that interval. For c≥3 all recorded maxima are at least 2. Therefore a final identity pad changes none of the last addresses.

Insert arbitrary zero-height gates at the m+2 distinct marked times {0,1,3,…,1+2m}; zero gates act as identity. If a length e_j pad is inserted at the jth such time, it shifts that last address and all later ones by e_j, not earlier ones. The address increments recover the pad lengths successively. Pad the remaining length at the end. For a fixed original word of length w, this gives C(n−w+m+2,m+2) distinct tables at every n≥w. It proves the stated degree bound using no automaton census.

The same padding lemma certifies the degree c+1 whenever a finite word attains c+1 different last addresses and its terminal heights are all strictly below their maxima. The following short words prove this through cap 13. The witnesses are checked by direct folding; no claim of length minimality is made.

```js
const W = {
2:[2,1,2,2,1],
3:[3,1,1,2,3,2],
4:[3,3,2,2,1,2,2],
5:[4,5,4,4,4,3,3,1,4,1,3,1,3,5],
6:[5,6,1,1,5,2,5,4,4,5,4,4,2,4,3],
7:[7,1,7,6,4,7,6,6,7,4,6,7,1,2,6,3,2,2,4,7,7],
8:[7,7,1,6,6,5,6,8,7,4,6,3,6,8,4,5,4,5,2],
9:[8,7,7,9,8,5,6,9,9,2,7,6,6,5,5,6,1,1,5,2,5],
10:[9,10,9,8,1,9,8,8,1,10,9,9,8,6,8,10,7,3,8,1,6,5,7,9,2,10,10,4,6,7],
11:[10,10,9,9,1,10,2,7,9,11,3,9,8,8,4,8,2,2,8,3,4,8,7,7,8,4,5,3,7,1,3,7],
12:[12,1,11,1,12,11,11,10,10,1,2,9,10,7,10,3,11,9,9,4,7,6,9,5,7,4,9,9,7,5,9,1,9,2,8,8],
13:[12,12,1,10,11,13,2,1,8,11,1,13,10,10,9,10,5,5,5,10,1,8,10,2,11,6,7,5,9,3,13,3,5,8,12,6,9]};
for(const [C,w] of Object.entries(W)){const c=+C, addr=new Set;
 for(let i=0;i<=c;i++){let x=i,m=i,t=0;for(let j=0;j<w.length;j++){x=Math.abs(x-w[j]);if(x>=m){m=x;t=j+1;}}
  if(x>=m||addr.has(t))throw Error(C);addr.add(t);}
}
```

The [first marked join’s finite affine pooling](https://github.com/eliottcassidy2000/math/blob/9ea8ba8af6a63995ec394a2a1d2d1ceb1ddb48e8/research/gilbreath-first-join-optimal-finite-additive-pools.md) counts necessary distinct outputs rather than edge words; here each extra pad changes a distinct necessary address. The [two-collar predictive query bound](https://github.com/eliottcassidy2000/math/blob/99b03db906923e81cb509b50153d0d1be393d029/research/gilbreath-exit-zero-query-cost-versus-memory.md) distinguishes storage from probing. This note lower-bounds the former for a known cap, and [the composable cap handoff](https://github.com/eliottcassidy2000/math/blob/437de6075206ad3b6d638b4ea3af39e0b8871444/research/gilbreath_cap_handoff_composable_boundary_summaries_20261215.md) provides the separate bounded-wall setting in which such storage can help. No uniform prime cap is asserted.
