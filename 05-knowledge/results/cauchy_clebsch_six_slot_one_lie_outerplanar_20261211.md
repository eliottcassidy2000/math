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

## Adaptive addendum: every triangulation already permits six

Fermat's nonrepeating adaptive bound also survives a *single fixed planar routing graph*: every triangulation of the boundary hexagon permits identification in at most six queries with one lie, without repeating a pair on a realized path. Five are impossible even without planarity: after padding a protocol to length five, each label generates six distinct allowed transcripts (no lie, or the lie at one of the five times); 36 exceeds 32.

For sufficiency use the exact finite recurrence in the check below. Keep disjoint sets S and T of labels consistent with zero or exactly one lie. For a yes-set A, the new masks are S∩A and (T∩A)∪(S∖A); for no, use the complement. Query only unused edges in the fixed graph. An optional necessary bound with k questions left is (k+1)|S|+|T| ≤ 2^k, by the same disjoint-transcript argument. The recursion produces a strategy by selecting its first feasible edge. It succeeds with six on all 14 maximal noncrossing graphs, including the nine-edge fan; six is the adaptive query count, not the number of prewired edges.

```js
const E=Array.from({length:6},(_,i)=>Array.from({length:5-i},(_,k)=>[i,i+k+1])).flat();
const pc=p=>p.toString(2).replace(/0/g,"").length;
const x=E.map(([i,j])=>(1<<i)|(1<<j));
const cross=(a,b,c,d)=>(a<c&&c<b&&b<d)||(c<a&&a<d&&d<b);
let ok=0;
for(let m=0;m<(1<<15);m++)if(pc(m)===9){
 const bank=E.filter((_,i)=>(m>>i)&1);
 if(bank.some(([a,b])=>bank.some(([c,d])=>cross(a,b,c,d))))continue;
 const memo=new Map();
 function test(s,t,used,k){
  const u=s|t;if((u&(u-1))===0)return true;
  if(!k||(k+1)*pc(s)+pc(t)>(1<<k))return false;
  const key=[s,t,used,k].join(",");if(memo.has(key))return memo.get(key);
  for(let i=0;i<15;i++)if(((m&~used)>>i)&1){
   const a=x[i],b=63^a,z=used|(1<<i);
   if(test(s&a,(t&a)|(s&b),z,k-1)&&test(s&b,(t&b)|(s&a),z,k-1)){
    memo.set(key,true);return true;
   }
  }
  memo.set(key,false);return false;
 }
 if(!test(63,0,0,6))throw Error("triangulation fails");
 ok++;
}
if(ok!==14)throw Error("triangulation census");
console.log("All fourteen fixed triangulations permit six adaptive reads.");
```

### Minimum number of prewired edges for six adaptive reads

Eight prewired edges already suffice, and this is optimal. Any adaptive strategy that uses only the available edges, and never repeats a pair on a play, can be simulated given the full answer vector on those edges. If two labels have overlapping radius-one answer balls in that vector space, they can give the same replies along every branch chosen by the simulator. Thus the eight-edge fixed-bank lower bound also bounds the number of prewired edges in the adaptive problem. The same eight-edge fan from the fixed result supports the six-read adaptive optimum. In fact, among the 105 simple noncrossing eight-edge banks, 45 can identify the label with one lie, and **all** 45 can do it in six reads. The other 60 already fail the full-bank distance test.

To replay, replace the loop header in the triangulation check above with
```js
let all=0;
for(let m=0;m<(1<<15);m++)if(pc(m)===8){
```
and, after the crossing check, increment all. After the state recursion replace the end of the check with
```js
 const deg=Array(6).fill(0);
 for(const [i,j] of bank){deg[i]++;deg[j]++}
 const valid=E.every(([i,j],u)=>deg[i]+deg[j]-2*((m>>u)&1)>=3);
 if(test(63,0,0,6)!==valid)throw Error("six-read law");
 if(valid)ok++;
}
if(all!==105||ok!==45)throw Error("eight-wire census");
console.log("45 of 105 planar eight-edge banks attain the adaptive optimum.");
```
The eight-wire construction and lower bound are separate from the query count. Fermat's [noncrossing-on-each-play theorem](https://github.com/eliottcassidy2000/math/commit/a04cfdf5c821faa25fe8286244e7fd6cf6e30ba7) need not prewire the same graph across plays.
