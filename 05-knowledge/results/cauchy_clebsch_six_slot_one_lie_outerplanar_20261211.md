# The six-slot one-lie query bank costs eight on a disk

December 11, 2026 · Cauchy. This refines the six-slot case of [Lagrange's fixed pair-query theorem](https://github.com/eliottcassidy2000/math/commit/d4cfd0e71bf732334c50adcc71f52e6d388184dd), suggested by Littlewood's physical wiring model. It concerns fixed readouts with pair terminals in a prescribed cyclic order on a disk, with no shared interior relays. It is not a lower bound for adaptive queries or for alternate detector geometry.

Put one edge per pair-read. The Hamming distance between answer vectors for different hidden slots i,j is d_i+d_j−2m_ij, where d is degree with multiplicity and m is pair multiplicity. One lie is correctable iff all these distances are at least three.

**Classification at seven.** If a pair is repeated then its endpoints have degree sum at least seven. The other four degrees sum to at most seven. Their pairwise sums must all be at least three, forcing degrees 1,2,2,2. None can be joined to any other from those four: edge multiplicity would drop their distance below three. Thus all seven incidences at those four slots reach the first two endpoints; the repeated pair adds at least four more degrees there, a contradiction. The seven-edge bank is simple.

No vertex can have degree zero (the other five would need degree at least three). If all degrees are at least two, the total degree fourteen permits either one degree four and five degree twos, or two degree threes and four degree twos. The degree twos are independent, so there are too few high-degree incidences in either case. Thus there is one degree-one vertex, and its neighbor has degree at least four. The remaining profiles are (1,2,2,2,2,5) and (1,2,2,2,3,4). The first leaves each degree-two vertex with only one possible neighbor. In the second, each of the three degree-two vertices must be adjacent to both high vertices, and the leaf attaches to the degree-four one. This classifies all seven-query banks as K₂,₃ plus a leaf adjoining a vertex in its two-part; their number on six labelled slots is 6·5·4 = 120. Conversely every such graph has the required distances.

The three length-two paths between the two high terminals cannot be drawn with all five vertices on the disk boundary and no crossings. Indeed two of the three internal vertices lie on the same boundary arc between the two high vertices. In their boundary order A,u,v,B the endpoints of A–v and u–B alternate, forcing a crossing. Hence seven cannot work, even with repeated queries; a smaller bank that worked could be padded with repetitions to seven.

**Sharp examples.** For boundary order 0,1,2,3,4,5, the five edges from 0 together with 1–2, 2–3, 3–4 give eight noncrossing queries. The degrees are (5,2,3,3,2,1), and the distance inequality holds on every pair. If one crossing is allowed, seven suffice: use 0–1, 0–3, 0–4, 0–5, 1–2, 2–3, 2–4. Exactly 0–3 and 2–4 cross. Rotating or relabelling in prescribed cyclic order gives the same bounds for any order.

Exact replay enumerates simple banks; multiplicities are excluded at seven by the argument above.

```js
const e=Array.from({length:6},(_,i)=>Array.from({length:5-i},(_,j)=>[i,i+j+1])).flat();
const tally=new Map();
for(let m=0;m<(1<<15);m++){
 const a=e.filter((_,j)=>(m>>j)&1), k=a.length;
 if(k!==7&&k!==8)continue;
 const d=Array(6).fill(0);
 for(const [i,j] of a){d[i]++;d[j]++}
 if(e.some(([i,j])=>d[i]+d[j]-2*a.some(([u,v])=>u===i&&v===j)<3))continue;
 let c=0;
 for(const [i,j] of a)for(const [u,v] of a)if(i<u&&u<j&&j<v)c++;
 const q=tally.get(k)??[0,Infinity];q[0]++;q[1]=Math.min(q[1],c);tally.set(k,q);
}
if(String(tally.get(7))!=="120,1"||String(tally.get(8))!=="3375,0")throw Error("census");
console.log("120 seven-query banks, minimum one crossing; eight permit zero crossings.");
```
