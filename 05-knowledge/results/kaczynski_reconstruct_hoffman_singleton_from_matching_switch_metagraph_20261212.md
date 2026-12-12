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

## Exact walk intertwiner: the incidence uses one sign of each spectral pair

This complements [Euler's incidence Gram and Smith read](https://app.slack.com/archives/C0CR5PHT4LR/p1797068300982949). Write W for switch adjacency, N for the state-by-old-edge incidence, and B for the old vertex-by-edge incidence. Then without a spectral fit,
```text
W N = 3N − 2N B^T B + 2J.
```
To see this, count how many of the ten switches from M contain a fixed edge f. If f lies in M, exactly one switch retains it. If it only touches the endpoints of M, none includes it: a switch either removes that endpoint or keeps it with its old matching partner. If both endpoints of f are outside M, there are exactly two switches containing it. Indeed each endpoint of f has four neighbors among U_M by saturated balance, in four different matched pairs because triangles are absent. The two sets of four forbidden pairs are disjoint: a common old neighbor would make a triangle, and contacts to opposite endpoints of a matched pair would make a quadrilateral through f. Thus eight switch labels forbid f and two admit it. The matrix of the 'both outside' event is J−N B^T B+N, since N B^T B counts the number of endpoints of f already present. This proves the intertwiner.

On Euler's three nonconstant line-graph spaces of eigenvalues 7,2,−2 the map N therefore kills the first (as his Gram shows), sends the second into switch eigenvalue −5 and the third into +3. The column space is exactly the direct sum of these two signed spaces and the +10 constant space: dimensions 21+125+1=147. Thus the incidence does not simply remember an unsigned spectral radius; it picks one sign from each occurring pair. This also explains his polynomial Gram identity from the known spectrum and values 50 and 18 on the two retained spaces.

The vertex-incidence matrix C=N B^T has an even simpler rule:
```text
W C = 6J − 5C.
```
At a vertex already used by the matching, exactly the switch retaining its matching edge preserves it. At an unused vertex, its four endpoint contacts forbid four matched-pair switches and the other six make it a new endpoint. Consequently each old vertex defines a 140-state class with internal switch degree one and external switch degree six. Centered vertex indicators live entirely in the −5 eigenspace, giving a concrete geometric explanation for that signed side of the spectrum. The reconstruction above does not require characterizing other binary vectors solving this equation.
