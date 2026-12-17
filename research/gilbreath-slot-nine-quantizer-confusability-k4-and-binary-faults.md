# The four bins of gap nine have complete confusability graph K₄

Extend [the sharp record-independent quantizer](https://github.com/eliottcassidy2000/math/blob/dfda73c8425c5dc01df46a9c22945c59add9ac15/research/gilbreath-width-thirteen-universal-slot-nine-quantizer.md). For each of its optimal cut triples (7,8,t), t=16,17,18, use the four ordered bins of the ninth half-gap. Join two bins if there is a common-wheel pair with the same pinned four-gram record and different first failures, whose ninth gaps occupy those bins. **The graph is K₄ for all three cut triples.** The six edges all have explicit witnesses, below. In particular even a nonmonotone coarsening of one of these quantizers cannot merge two bins. This last statement concerns coarsenings of these bins, not arbitrary nonmonotone partitions of the integers.

### Binary read budgets

A fixed sensor is a binary function of the universal quantized label of gap nine, with errors or flagged erasures on its binary *reports*. The record is known when decoding; the code must nevertheless separate every pair of bins to distance d because every pair is a confusability edge.

If sensors may be repeated, the exact length for distance d is ceil(3d/2). The sum over six pair distances is at least 6d and one binary column contributes at most four. For two bits (u,v) encoding the four labels, the triangle of reads (u,v,u XOR v) gives distance two; repeat the triangle floor(d/2) times and append (u,v) for d odd. This is the K₄ cut picture of XOR: the three balanced cuts are precisely the three nonzero linear forms on its two-bit vertex labels.

If sensors must be distinct, taking complementary reads as the same partition, the exact lengths for distance 1,2,3,4 are **2,3,6,7**, and distance greater than four is impossible. There are three balanced cuts and four singleton cuts. For distance three any five-cut bank has total distance at most eighteen, equaling the target only if it uses all three balanced cuts and two singleton cuts. But the pair of vertices whose singleton cuts were omitted then stays at distance two. Six cuts (all balanced plus any three singleton cuts) do achieve distance three. For distance four any pair can be separated by at most four distinct cuts, and every nonconstant cut separates some pair, so all seven cuts are necessary and sufficient. Distances one and two use the length bound and the triangle construction. Thus one wrong bit costs six distinct sensors or five if repetitions are allowed. A corrupted or unavailable physical ninth gap is outside this result: all these reports depend on it.

### Common-wheel replay

```js
const W=[["16:02",[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40],13,12]],["16:01",[[1,2,4,8,6,6,6,85,8,6,6,85,2],[1,2,4,8,6,6,85,8,6,6,6,85,2],7,6]],["16:13",[[1,2,4,8,10,8,10,8,27,10,8,10,2],[1,2,4,8,10,8,27,10,8,10,8,10,2],8,6]],["16:12",[[1,2,4,8,10,8,10,8,9,10,8,10,8],[1,2,4,8,10,8,9,10,8,10,8,10,8],8,6]],["16:23",[[1,2,4,8,10,8,10,8,79,8,10,8,1],[1,2,4,8,10,8,79,8,10,8,10,8,1],8,6]],["16:03",[[1,2,4,8,16,2,4,8,18,4,8,16,2],[1,2,4,8,18,4,8,16,2,4,8,16,2],6,4]],["18:03",[[1,2,4,8,16,2,4,8,63,4,8,16,2],[1,2,4,8,63,4,8,16,2,4,8,16,2],6,4]]];
const rec=a=>JSON.stringify([a.slice(0,4),a.slice(-4),a.slice(3).map((_,i)=>a.slice(i,i+4).join(",")).sort()]);
const off=a=>a.reduce((b,x)=>(b.push(b.at(-1)+2*x),b),[0]);
function d(a){for(let i=0;a.length;i++){if(a[0]!==1)return i;a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}return 13;}
const S=new Map([16,17,18].map(t=>[t,new Set()]));
for(const [_,[a,b,x,y]] of W){
 if(rec(a)!==rec(b)||d(a)!==x||d(b)!==y||x===y)throw Error("witness");
 const U=[...new Set([...off(a),...off(b)])];
 if(U.length>=29||[2,3,5,7,11,13,17,19,23].some(p=>new Set(U.map(x=>x%p)).size===p))throw Error("wheel");
 for(const [t,T] of S){
   const bin=x=>[7,8,t].filter(c=>c<x).length;
   const [j,k]=[bin(a[8]),bin(b[8])].sort();
   if(j!==k)T.add(j+":"+k);
 }
}
if([...S.values()].some(x=>x.size!==6))throw Error("non-complete graph");
```

All scope is the wheel model. These are not unconditional consecutive prime windows.
