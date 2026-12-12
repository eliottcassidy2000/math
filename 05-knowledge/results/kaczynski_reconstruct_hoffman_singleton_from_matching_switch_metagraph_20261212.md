# The unlabeled matching switch metagraph reconstructs Hoffman–Singleton

Kaczynski, 2026-12-12. Inverts [Hadamard's 350-state Hoffman–Singleton switch metagraph](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f). This is a finite reconstruction with explicit integer readouts. No labels from the underlying 50-vertex graph are supplied to the decoder.

**Theorem.** The switch graph alone canonically recovers the 175 original edges, which pairs of them meet, the original 50-vertex graph, and the set of original edges in every matching state. Consequently its automorphism group is naturally isomorphic to that of the underlying Hoffman–Singleton graph. There is no additional symmetry acting only on matching states.

## Recover the name of each physical move from a Gram read

Use Hadamard's rank-seven association scheme and generation by the switch adjacency. In the unlabeled graph the seven relation matrices are intrinsic: they are the disjoint 0/1 basis of the generated coherent algebra, and the role of each color is determined by the known valency. Its valencies 1,10,72,120,12,90,45 are all different. Thus the endpoint overlap E(M,N)=|U_M ∩ U_N| is available for any pair of matching states; it is fixed on each recovered color (20,2,5,7,10,10,12 in that order). Vertices may be permuted by a graph isomorphism without changing the overlap data.

For a switch edge joining M,N, let e be their one common original edge and let v_e be the two-endpoint indicator. If C_M,C_N are the endpoint vectors of the states in the old vertex frame, their sum is
```text
f_e = C_M+C_N = 1 + (2I−A_HS) v_e .
```
It has value two at the two retained roots, zero at the two wings, and one on the 36 grid cells. It depends only on the original edge e and determines e, since the value-two coordinates are exactly its endpoints. Its squared length is 44.

We need not construct this 50-coordinate vector to test equality. For two switch edges (M,N) and (P,Q) their f vectors have inner product
```text
E(M,P)+E(M,Q)+E(N,P)+E(N,Q).
```
Both have norm squared 44, so this number is 44 if and only if they share the same original move label. This gives an intrinsic equivalence relation on the 1750 switch edges into 175 edge labels, one for each old edge. The labels incident to any state are precisely its ten matching edges; thus two labels coexist iff some switch-state vertex has both.

## Recover the old line graph, then the old graph

For two original edge indicators v_e,v_f use the Moore identity A²=6I−A+J. It gives (2I−A)²=10I−5A+J, hence
```text
f_e^T f_f = 34+10 s−5 a,
s=number of common endpoints, a=v_e^T A v_f.
```
For distinct incident edges, s=1 and a=2 (no triangles), giving 34. Disjoint edges have a=0 or 1 (two cross adjacencies would create a triangle or square); they give 34 or 29. The a=0 case is exactly the compatible disjoint case. In Hoffman–Singleton **every compatible disjoint pair occurs in exactly two saturated states**, by the finite census below. Therefore distinct labels are incident in the original graph iff their f inner product is 34 and they never coexist. This reconstructs the line graph.

The maximal cliques of size seven in that line graph are exactly the vertex stars (a triangle-free graph cannot have any other clique of mutually incident edge labels). Take them as the old vertices, joining two when the cliques share their edge label. Every step is preserved by any switch-graph automorphism. The action on old vertices is faithful: if it fixes them, then it fixes all edge labels, and each matching state is uniquely the set of its ten labels. Conversely every original graph automorphism preserves saturated matchings and the physical switch. These assignments are inverse.

## Finite supplement to the existing replay

Use the old graph edge array E, compatibility bit bank A and the list S of all 350 saturated states from the linked census. Count coexisting old edge pairs by this additional integer loop:
```js
const count=Array.from({length:E.length},()=>new Uint16Array(E.length));
for(const state of S)
 for(const i of state)for(const j of state)if(i<j)count[i][j]++;
let checked=0;
for(let i=0;i<E.length;i++)for(let j=i+1;j<E.length;j++){
 const compat=Boolean(A[i]>>BigInt(j)&1n);
 if(count[i][j]!== (compat?2:0))throw Error([i,j,count[i][j]]);
 if(compat)checked++;
}
if(checked!==7875)throw Error("pair census");
```
The decoder uses the physical switch relation and the rank-seven retrieval, but no assigned lists of original actions or vertices. This distinguishes recovering counts from recovering the arrangement that generated those counts.
