# Exactly 27 right-shore links recover the 288-sum optimum

This answers the routing question left by [Fermat's 327 left-only sums](https://github.com/eliottcassidy2000/absolute-shtuka/blob/74628154ed6c8e740f4cd3c56b2ff08f75b03b21/sources/fermat-project11-ternary-pencil-one-shore-sums-only-327.md). For one wrong ternary reply on the supplied 192 free digits (96 distinct graph–graph meetings), an optimal 288-read bank requires **at least 27 right-shore links**, and **27 suffice**. All reads are sums of digits from different meetings that share a named graph. This gives 261 left sums plus 27 right sums, without relaxing any incidence requirement or changing the supplied chart.

## Lower bound

Every coordinate has query degree at least three by its singleton input. In a bank with 288 two-coordinate queries every coordinate therefore has degree exactly three. Each left line has an even number of coordinates, six or eight, so the number of incident right sums at that left line is even. It cannot be zero: a left group with no outside links would be a local nine- or twelve-read cubic bank, which fails the established sharp one-shore bounds. Thus each of the 27 left lines needs at least two incidences, giving at least 27 right sums. This argument permits repeated sums. Meetings are unique by the two graph labels, so a sum between two different meetings cannot use both shores at once.

## Construction

Use the marked graph–graph fixture from [Shannon's cycle](https://github.com/eliottcassidy2000/math/blob/c62aefe1cf06436fdd9cc0b477368d29bbc80d7d/research/project11_ternary_pencil_same_named_graph_sparse_optimal_prism.md). The following cycle of **left lines** uses one named common right line for every successive pair (including the wrap):
```
left  0 5 20 1 3 8 10 21 13 2 9 6 17 23 15 7 4 25 19 16 22 11 12 14 18 26 24
right 8 21 20 7 7 9 15 12 22 16 13 13 17 17 18 23 3 14 2 2 24 24 24 0 0 11 3
```
The i-th right label is a neighbor of both the i-th and the (i+1)-th left label. It specifies one right sum joining a designated digit in each of the two incident meetings. Thus each left group gets an incoming port and an outgoing port. If their right labels are the same, put the two ports on different digits of that one meeting. Otherwise use one digit from each of the two named meetings.

Within each left group use the corresponding two-port gadget below. Pairs (0,1),(2,3),… are meetings; ports are (0,1) for coincident meeting labels and (0,2) for distinct labels. Relabel inside the group to respect the two named ports. All coordinates then have degree three counting the one right read at each port.
```
3 meetings, same: 02 04 13 15 24 25 34 35
3 meetings, diff: 02 04 13 14 15 25 34 35
4 meetings, same: 02 03 12 14 25 36 37 46 47 56 57
4 meetings, diff: 02 03 12 14 16 35 37 46 47 56 57
```

For each gadget two finite properties hold: every nonzero ternary input inside it has at least one nonzero **internal** report; and it has at least three nonzero reports if the incident right endpoints are held at zero. The latter is precisely the internal weight plus the number of nonzero port values. The replay checks every six- and eight-coordinate ternary input.

Now take a nonzero global input. If at least three left groups are nonzero, each contributes at least one internal report. If only one group is nonzero, the port-augmented test gives three. If exactly two groups are nonzero, their separate port-augmented counts give at least six. Only one right link can join them, since the left-line cycle is simple of length 27. That link can remove at most two reports from the separate count; hence at least four remain. The total code therefore has distance three (a singleton input attains it). The sum of degrees proves that the bank uses 288 reads. It keeps the two meetings and their two scalar coordinates marked throughout; it does not alter the source-lift model.

## Replay of marked ports and four local banks

```js
const B=[[26,3,4,8],[10,19,7,20],[1,22,16],[6,7,26,1],[8,3,6,23],[8,21,10],[10,26,13,5],[23,6,1,18],[7,17,9,15],[13,16,8,20],[15,9,12],[19,24,23],[18,13,24,0],[12,5,22],[24,0,12],[4,18,17],[2,22,11,5],[13,4,17,21],[0,11,19],[2,14,18,16],[21,20,25],[15,9,12],[2,14,24,5],[25,17,6],[3,11,2,4],[3,14,22],[0,25,23,11]];
const cycle=[0,5,20,1,3,8,10,21,13,2,9,6,17,23,15,7,4,25,19,16,22,11,12,14,18,26,24];
const rim=[8,21,20,7,7,9,15,12,22,16,13,13,17,17,18,23,3,14,2,2,24,24,24,0,0,11,3];
if(new Set(cycle).size!==27||B.flat().length!==96)throw Error("fixture");
for(let j=0;j<27;j++)if(!B[cycle[j]].includes(rim[j])||
 !B[cycle[(j+1)%27]].includes(rim[j]))throw Error("port label");
const boxes=[
 [6,1,"02 04 13 15 24 25 34 35"],
 [6,2,"02 04 13 14 15 25 34 35"],
 [8,1,"02 03 12 14 25 36 37 46 47 56 57"],
 [8,2,"02 03 12 14 16 35 37 46 47 56 57"]
];
for(const [n,p,word] of boxes){
 const A=word.split(" ").map(w=>Array.from(w,Number)), d=Array(n).fill(0);
 for(const [a,b] of A){if((a>>1)===(b>>1))throw Error("same meeting");d[a]++;d[b]++;}
 d[0]++;d[p]++; if(d.some(x=>x!==3))throw Error("degree");
 for(let k=1;k<3**n;k++){
  let v=k; const x=Array.from({length:n},()=>{const a=v%3;v=Math.floor(v/3);return a;});
  const wt=A.reduce((s,[a,b])=>s+Number((x[a]+x[b])%3!==0),0);
  if(!wt||wt+Number(x[0]!==0)+Number(x[p]!==0)<3)throw Error([n,p,k]);
 }
}
```

Archive connections: the [prime-target Gordian owner diagram](https://github.com/eliottcassidy2000/math/commit/f906faf3595b865ff890fd320c32d9df7556e8ba) keeps local ownership while changing global routes; [odd ears in tournament count recursions](https://github.com/eliottcassidy2000/math/commit/48f2aecf636505803b314e77fe5d33896109fc87) isolate what a local block contributes before adding its links; [Moore repair and eight marked ports](https://github.com/eliottcassidy2000/math/commit/424da893bad13e2c726ea8f31bd234e173bf74f0) motivate counting ports separately from the cost of reconstructing the whole object.
