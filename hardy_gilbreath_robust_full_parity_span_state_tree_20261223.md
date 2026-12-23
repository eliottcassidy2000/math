# Robust full-parity recovery from physical spans in the Gilbreath erasure bank

2026-12-23. The parity bits of 5ee6996e are not merely independent reads. There is an exact quotient connecting physical contiguous spans to a complete logical probe graph. Combined with the historical Harary pairwise-probe budget (9eada52c), this gives **sharp robust parity read counts** for the actual 16,384-gap certificates, with no physical span reread. Exact adjacent sums and exact gaps outside the blocks are assumed correct; E wrong and F erased responses are on the additional parity queries. No infinite Gilbreath conclusion.

## Prefix state tree
There are B disjoint blocks; the measured adjacent sums leave one parity variable v_j in each. Each raw gap in that block has known reference parity XOR v_j, while outside gaps are known. Write the prefix parity variation at position i as a linear form P_i in v. Along a block, P alternates between the state just before its start and that state XOR v_j. After a block of even length it returns to the old state; after an odd block the new state persists. Each new block introduces exactly one new distinct state, because v_j has not occurred earlier. Therefore the set of prefix forms has exactly B+1 elements, and the B edges connecting old/new states form a tree, with one independent variable on each edge. The tree has a spine of odd blocks and even blocks as leaves.

Every assignment to the B original variables corresponds uniquely to a labeling of these B+1 state vertices by bits with the initial vertex fixed at 0: recover v_j by the endpoint XOR of its tree edge. For any two distinct state vertices choose one physical prefix position realizing each. A parity query of the intervening contiguous gap span gives the XOR of those two state labels after subtraction of known reference parity. Any logical edge can thus be realized by a physically distinct span, with one chosen representative per state. These additional probes do not overlap in identity with any of the already-read exact individual gaps outside blocks or the adjacent sums inside blocks: both kinds of original readings have equal logical endpoint states.

This is a complete graph of available logical pairwise probes. Physical spans between different representatives of the same pair are parallel logical edges; they are unnecessary for the following optimal range.

## Optimal robust cost
Let n=B+1 and m=2E+F+1. For 2<=m<=B, the sharp minimum number of distinct physical parity spans is
  ceil(n m/2).
For m=1 the optimum is B. This is for recovery of the WHOLE block parity assignment, equivalently the actual row-D parity: distinct block assignments have distinct row-D parities by the retained finite Rule90 cone argument. It is not the cost of only the final apex parity.

A probe bank induces a graph, possibly with parallel edges, on the n states. Difference of two labelings is a vertex bipartition with the root color fixed, and the number of changed probe values is exactly the size of its crossing edge cut. Thus the code distance equals the minimum cut. Correction of E wrong bits and F known erasures requires and suffices distance >=m. Necessity follows by erasing up to F of the differing probes and dividing at most 2E remaining differences into two error sets. Thus every state has probe degree >=m; counting endpoints gives the lower bound, even allowing multiple physical spans for one logical pair. Connectedness gives n-1 when m=1.

For existence use the Harary simple graph:
- m=2k: vertices on a cycle; join to the nearest k in each direction.
- m=2k+1, n even: start with the preceding cycle power; add antipodal pairs.
- m=2k+1, n odd: put t=(n-1)/2 and add pairs (i,i+t), i=0,...,t (mod n).
Its number of edges is exactly ceil(nm/2). Direct connectivity proof: deleting fewer than 2k vertices cannot disconnect the cycle power, since two separating deleted runs each need at least k consecutive deleted vertices. If exactly 2k deletions can split the remaining graph, there are two such gaps of length k and two surviving intervals of lengths a<=b. For even n take the first vertex of the smaller interval: its antipode lies in the other. For odd n, both sites at distances t and t+1 forward are in the other interval (a+b is odd so b>=a+1); every vertex has at least one of these two extra edges. Thus no deletion of <=2k vertices disconnects the odd-degree graph. Vertex connectivity at least m implies edge connectivity at least m; alternatively apply the standard elementary inequality between vertex and edge connectivity. A tree attains the noiseless tariff.

A polynomial decoder does NOT need to search 2^B assignments. Remove the announced erased edges; every root-to-state cut retains at least 2E+1 edges. Find 2E+1 edge-disjoint paths from the root to the state using unit-capacity flow. Their path XORs are votes; at most E are contaminated by wrong edges, because paths are edge-disjoint. Majority recovers that state's label. Recover the original parity variables along the prefix-state tree edges and use the already-proved magnitude erasures on the certified actual parity class. No noisy edge is reread.

## Actual bank cost
For the count-optimal 1,246 blocks (433 odd), the actual physical prefix census gives 1,247 distinct states, minimum physical state multiplicity one. For the length-optimal 948 blocks (332 odd), it gives 949 states, again minimum multiplicity one. Therefore:
| wrong E | erasures F | count-optimal 1246 blocks | length-optimal 948 blocks |
|---|---|---:|---:|
|0|0|1246|948|
|0|1|1247|949|
|1|0|1871|1424|
|1|1|2494|1898|
These are additional parity bits, not exact raw integer reads. The two underlying exact-read counts are 15,138 and 15,436 respectively. For m>B, the simple-state graph is insufficient but physically distinct parallel probes may help; the optimal tariff then depends on prefix multiplicities and is not asserted here.

## Exact graph replay
```js
let cases=0,cuts=0;
for(let n=3;n<=16;n++)for(let m=2;m<n;m++){
 let edges=new Set(),add=(i,j)=>{if(i===j)throw Error("loop");edges.add([Math.min(i,j),Math.max(i,j)].join(","))};
 let k=Math.floor(m/2);
 for(let i=0;i<n;i++)for(let d=1;d<=k;d++)add(i,(i+d)%n);
 if(m%2){
  if(n%2===0){for(let i=0;i<n/2;i++)add(i,i+n/2)}
  else{let t=(n-1)/2;for(let i=0;i<=t;i++)add(i,i+t)}
 }
 if(edges.size!==Math.ceil(n*m/2))throw Error("size");
 let E=[...edges].map(s=>s.split(",").map(Number)),min=Infinity;
 for(let b=1;b<(1<<(n-1));b++){
  let d=0;for(let [i,j] of E)d+=((b>>i)^(b>>j))&1;
  min=Math.min(min,d);cuts++;
 }
 if(min!==m)throw Error([n,m,min]);cases++;
}
console.log({cases,cuts}); // 105,851867
```
The actual prefix census uses arbitrary-size binary integers: scan the selected blocks, XOR their independent label at each member gap, and count distinct prefix values. It does not require enumerating parity assignments. This was executed for both optimized banks.

## Structural transfers
- 9eada52c, historical optimal pairwise Harary probe budget: the new content is a literal complete logical pairwise graph realized by the physical span bank after collapsing its exact sums, including odd/even block structure and no extra original read duplicates.
- ad888361, optimal spatial span of Rule30 parity probes: the information graph and geometric realization are separate. Here every logical pair has a physical span, but if span length were priced the choice of representative becomes important.
- 7ec81063, parity obstruction beyond two closing-cycle cuts: testing a few named cuts is not enough for full recovery. Here all cuts are exactly the distance bank; edge connectivity captures the entire code.
This extends Nemenyi's one-apex odd-terminal-cut result to simultaneous full-parity recovery for the actual erasure construction, and connects Gauss's compatibility skyline to a robust named-channel decoder. It does not assume a universal prime-gap erasure theorem.
