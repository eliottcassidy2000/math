# Complete two-coordinate distance spectrum for the Paley(7) torus

Retain named arc readings and original cyclic-face readings as two independent types. For the 240 labelled oriented words, the exact unordered pair counts by (arc distance, face distance) are:

| Arc distance | Face distance : pair count |
|---:|---|
| 6 | 12 : 840; 18 : 1680 |
| 7 | 12 : 2520 |
| 9 | 12 : 1680; 24 : 2520 |
| 10 | 18 : 5040 |
| 11 | 18 : 5040 |
| 12 | 12 : 1680; 24 : 2520 |
| 14 | 12 : 2520 |
| 15 | 12 : 840; 18 : 1680 |
| 21 | 0 : 120 |

A different pair shares an original arc observation at most radius r iff its arc distance is at most 2r. For exact radius r on 21 arcs, the criterion instead is even arc distance at most 2 min(r,21−r). Thus the componentwise minimum distance is always the single point (6,12) for exact radii 3–18 and at-most radii 3–10. At at-most radius 11 or larger the only additional minimal point is (21,0).

Consequently if **all** supplemental arc and face coordinates are read but up to e_A independent arc bits and e_F independent face bits can lie, zero-error decoding is possible precisely when no eligible pair can be confused on both channels. Thus for exact radii 3–18 or bounded radii 3–10, the criterion is **e_A≤2 or e_F≤5**. At at-most radius 11 or greater, also require **e_A≤10** because of the converse pair. Replace each 2e by 2e+s if there are also s known erasures on that channel: the criterion is (2e_A+s_A<6 or 2e_F+s_F<12), and additionally 2e_A+s_A<21 in the converse regime. This uses full supplemental panels, not minimum coordinate budgets.

With all 35 faces and only k named arc reads, a simple sharp consequence is available once converse pairs are eligible: if 2e_F+s_F<12, then exactly **2e_A+s_A+1** arc reads are necessary and sufficient (when this is at most 21). Any two nonconverse Paley charts are already distinguished by the face channel; converses differ in every named original arc, so no arc position is special. Before the converse threshold, the full face channel needs no original arc mark at all under that same face fault bound.

## Exact replay
Run [Hadamard's mixed-read script](./hadamard-paley7-fixed-arc-and-face-read-frontiers.md) up through its initialization of A and F, then:
```js
const H={};for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
 const k=pc(A[i]^A[j])+","+pc(F[i]^F[j]);
 H[k]=(H[k]??0)+1;
}
const want={"6,12":840,"6,18":1680,"7,12":2520,"9,12":1680,
 "9,24":2520,"10,18":5040,"11,18":5040,"12,12":1680,
 "12,24":2520,"14,12":2520,"15,12":840,"15,18":1680,"21,0":120};
if(Object.keys(H).length!==Object.keys(want).length||
 Object.keys(want).some(k=>want[k]!==H[k]))throw Error("joint spectrum");
```

The separation criterion uses adversarial errors on the two supplemental channels, conditional on the initial corrupted arc word and its stated radius. It does not substitute recomputed noisy faces for original face readings.
