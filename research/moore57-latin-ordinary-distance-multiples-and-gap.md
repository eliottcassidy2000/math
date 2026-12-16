# Sharp ordinary-count budgets at distances 4, 5, and 6

In the [six-bit Latin chart](https://github.com/eliottcassidy2000/math/blob/aaefac28e740bbeebb1937a7fdd863a9a0be1da7/research/moore57-latin-ordinary-count-one-error-exact-ten.md), a query reads a sum of two chosen literals from distinct families. Repeated logical reads are allowed as separate reports. The exact fixed costs at distances 4, 5, and 6 are 12, 15, and 18, respectively. More generally, **3d reads suffice and are optimal for every d≥4**. This is a local error/erasure decoding problem.

All lower bounds are singleton cuts: flipping one orientation bit changes exactly the reads involving it, so every one of the six positions needs degree d and there must be at least 3d queries.

For d=4 choose the twelve unsigned sums on the edges of the complete tripartite graph K(2,2,2). Every proper nonempty cut has size at least four. For a global flip, the changed answers are the monochromatic edges; each of the eight triangles needs one, and an edge lies in exactly two triangles. So there are at least four.

For d=5 add one opposite-literal query for each edge of any cross-family perfect matching to the distance-four bank. Proper cuts of size at least five are already sufficient, and the only cuts of size four are singletons and their complements (each picks up a matching edge). At a global flip, at least four unsigned queries change. If exactly four change, the underlying unsigned sign partition has a mixed matching pair: otherwise each side would be a union of whole matching pairs. Then its cut has at most eight edges, with equality only if one side consists of a single matched pair, which has an internal edge and hence cut size six, not eight. More directly every nontrivial union of matching pairs is a pair or its four-vertex complement, of cut size six. Thus at least one added opposite-literal query changes.

For d=6 append the six unsigned reads of a spanning six-cycle instead. Proper cuts gain at least two cycle edges. On a global flip, the number of monochromatic base-graph edges is even, since the base graph has even degrees. Only a base count of four needs help; such an assignment cannot alternate on the added cycle, since its two alternating classes are triples, each containing one node from every family if the cycle is ordered A0 B0 C0 A1 B1 C1. Each such triple is a triangle, so the base count would be six. The number of additional monochromatic cycle edges is even and positive, hence at least two.

For d=7 add nine reads to the unsigned complete tripartite bank. Number the three families {0,1}, {2,3}, {4,5}. The added pairs and complemented-second flags are:
```js
const extra=[[0,3,1],[0,4,1],[0,5,0],[1,2,0],[1,3,0],
 [1,5,0],[2,4,1],[2,5,0],[3,4,0]];
const base=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if((i>>1)!==(j>>1))base.push([i,j,0]);
const code=Array.from({length:64},(_,x)=>[...base,...extra].map(([i,j,s])=>
 (x>>i&1)+((x>>j&1)^s)));
let d=21;
for(let i=0;i<64;i++)for(let j=0;j<i;j++)
 d=Math.min(d,code[i].filter((v,k)=>v!==code[j][k]).length);
if(d!==7)throw Error(d);
```
This is a 21-read certificate. Distances add under concatenation. The generators 4, 5, 6 and 7 give every d≥4, so all attain the lower bound 3d. For completeness d=2 has exact cost six: use two complementary-sign sums on each edge of a cross-family matching; on a changed pair, both reports change. The same six reads work at d=1, and the [affine adversary](moore57-six-star-first-parity-only-trade-six-by-twelve.md) makes this optimal. The d=3 cost is ten as in the linked proof.
