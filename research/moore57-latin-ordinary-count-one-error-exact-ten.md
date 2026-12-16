# Ten ordinary pooled reads correct one wrong report in the six-bit Latin chart

The full named Latin chart has six binary orientation coordinates in three groups of two, and any cross-group pair of bits can be queried as an ordinary sum of chosen literals. The anchor/bundle/owner names and outside contribution are supplied. Compare the [18-read carry-only bank](https://github.com/eliottcassidy2000/math/blob/6995e5492b8e0d81464ffa74cdb2039b9d9800e5/research/moore57-latin-carry-one-fault-sharp-eighteen.md) and the [nine-read parity quotient bank](https://github.com/eliottcassidy2000/math/blob/294e918bd48d0222f4ef87833c4c7f8d5ce981f5/research/moore57-six-star-latin-optimal-noisy-parity-read-bank.md). This concerns a wrong *reported count*, not faults in the underlying graph.

**Exact cost: ten fixed ordinary counts for one error.** More generally, the Hamming distance of any signed pooled bank is
```
min over nonempty S [ cut_size(S) + frustration(S) ].
```
Here S is the set of flipped input bits. Every cut edge changes its answer. A query with both bits in S is unchanged exactly when the signs of their differences satisfy the edge transport relation. The frustration term is the minimum number of violated relations in the signed graph induced by S, minimized over signs on S. For each choice of S and signs, two actual binary words realize those signs and hence that distance. This unites the cut distance for the relative bits with the loop condition for the absolute bit.

Distance at least three requires degree at least three at every vertex by singleton flips. Thus nine queries would have cubic query graph, and it cannot have a double edge: the two endpoints' cut would have size at most two. A distance-three graph is connected. The only simple cubic graphs on six vertices are K3,3 and the triangular prism, by taking the complement (two triangles or a six-cycle).

For K3,3, satisfy all three edge relations incident with the first vertex of one shore. Then choose the sign of each remaining vertex of that shore to satisfy at least two of its three relations. This gives global frustration at most two, too low. For the prism, first impose the perfect matching relations across its two triangles. Each pair of corresponding triangle edges then either agrees on its required relative sign or disagrees. If k=1 or 2 such pairs disagree, the remaining agreeing pairs form a forest on the three matching positions, so they can all be satisfied and frustration is at most k. If k=0, at most one pair of two edges needs to be violated. If k=3, allow one matching relation to fail by reversing its transported sign: its two incident pairs now agree, those can both be satisfied, and there is just one conflicting pair plus the one failed matching edge. Thus the prism also has global frustration at most two. Nine queries cannot work.

For ten queries, write the groups as {0,1}, {2,3}, {4,5}. Query ordinary sums on pairs 02,03,04,13,14,15,25,35, and additionally query x0+(1−x2), x0+(1−x4). The following finite replay checks minimum distance exactly three; nearest-neighbor decoding therefore corrects one bad report.

```js
const bank=[[0,2,0],[0,3,0],[0,4,0],[1,3,0],[1,4,0],
  [1,5,0],[2,5,0],[3,5,0],[0,2,1],[0,4,1]];
const code=Array.from({length:64},(_,x)=>bank.map(([i,j,s])=>
  (x>>i&1)+((x>>j&1)^s)));
let minimum=10;
for(let a=0;a<64;a++)for(let b=0;b<a;b++)
  minimum=Math.min(minimum,code[a].filter((v,h)=>v!==code[b][h]).length);
if(minimum!==3)throw Error(minimum);
```

The two extra signed reads do not merely replicate the relative information. The distance expression shows exactly why they can protect the last common reversal too.
