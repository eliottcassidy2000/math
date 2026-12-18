# A sharp small-order audit for certifying a zero split tree

[Erdős's four-query strategy](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0278523ba2277d40ca94e8135dcac8fa74cbf7a2/sources/split-witt-six-mark-adaptive-four-named-tree.md) reconstructs an arbitrary six-name local tree. Consider a separate asymptotic cost: on the all-zero transcript, how many signed quartets are needed just to certify there is no internal split? This is also a lower bound for full adaptive recovery, and for certifying zero exponential charge in the critical split model. It is not a lower bound under a promise of strictly binary topology.

## Bounds and exact small values

For n≥5 the minimum certificate length B(n) satisfies
```
ceil(binom(n,2)/5) ≤ B(n) ≤ binom(floor(n/2),2) + (n odd ? floor(n/2) : 0).
```
The exact values for 6,7,8,9 names are 3,5,6,8. One fixed menu realizing each value is below. In particular the worst-case clean adaptive budget over arbitrary split trees is quadratic, even though bounded-degree, fully resolved phylogenetic cases permit much faster [adaptive topology reconstruction](https://pmc.ncbi.nlm.nih.gov/articles/PMC2267719/).

### Why pair covering alone is not enough

The queries along a zero transcript must hit every bipartition A|A^c with 2≤|A|≤n−2 in exactly two names on either side. Otherwise the transcript is also consistent with just that one edge at depth one. Conversely every actual internal edge is exposed by some such read: compatible edges contributing to its quartet use the same pairing, so they cannot cancel on the zero transcript. The alternative is realized for every residue size q≥n by taking two digit groups that split at depth one. Consequently this characterization applies even if the query choices are adaptive.

Call a pair *repeated* if it occurs in at least two queried quartets. Every pair occurs in some query by the 2|(n−2) tests. For any queried quartet Q, each triple T⊂Q must contain a repeated pair: Q itself fails to see the split T|T^c, and any query that does see it contains precisely one of its three pairs. It follows that the repeated pairs within Q cover the four triples of Q, requiring at least two repeated pairs. With exactly two they must be disjoint.

Write s for the number of queries and E=6s−binom(n,2) for the total pair repetition excess. The total number of repeated-pair incidences is at most 2E, because a pair occurring r≥2 times contributes r≤2(r−1). But it is at least 2s. Thus 5s≥binom(n,2). If equality holds, every repeated pair occurs exactly twice and every Q contains a perfect matching of repeated pairs. At each vertex v the number of incident queries is twice its repeated-pair degree r_v. Counting pairs through v gives 6r_v=n−1+r_v, so n≡1 mod 5 is necessary at equality.

### An explicit upper bank

Pair the names, leaving one unpaired if odd, and read every union of two of the pairs. For a nontrivial split among the paired names, either two marked pairs are cut (whose union hits the split), or at least one whole marked pair lies on either side (whose union again hits it). Indeed the only remaining possibilities would leave at most one name on one side. With an unpaired name x, the only previously uncovered nontrivial splits have side {x,y}. For each marked pair P add the quartet consisting of x, the two names of P, and one fixed name from a different pair. This catches both exceptional splits for every P.

### Small exact certificates (labels start at zero)

```
6: 0123 0145 2345
7: 0123 0124 0156 2456 3456
8: 0123 0145 0167 2357 2467 3456
9: 0123 0124 0156 0178 2568 3478 2567 3456
```
The lower bound above matches all four counts. Replay:
```js
for(const [i,bank] of [
 ["0123","0145","2345"],
 ["0123","0124","0156","2456","3456"],
 ["0123","0145","0167","2357","2467","3456"],
 ["0123","0124","0156","0178","2568","3478","2567","3456"]
].entries()){
 const n=i+6;
 for(let s=1;s<1<<n;s+=2){
  const h=s.toString(2).replace(/0/g,"").length;
  if(h<2||h>n-2)continue;
  if(!bank.some(q=>[...q].filter(v=>(s>>Number(v))&1).length===2))throw Error([n,s]);
 }
}
```

This recovers only the zero-versus-positive obstruction. It does not identify all depths on nonzero transcripts or solve gluing.
