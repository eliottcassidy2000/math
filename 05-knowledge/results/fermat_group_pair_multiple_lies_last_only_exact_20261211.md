# Several lies and a single adaptive pair: the exact budget

**Proved** for arbitrary nontrivial finite groups and unrestricted pair supports (repeated reports allowed). No claim about a prescribed graph of allowable comparisons, or several adaptive queries. The one-lie case is different.

This is the multi-lie counterpart to [the one-lie delayed-adaptivity discussion](https://github.com/eliottcassidy2000/math/commit/11318dddfb03235d55d9f23a859283d88be32b74), not a replacement for [Heraclitus's unrestricted adaptive two-lie budget](heraclitus_group_pair_two_lies_exact_even_orders_20261211.md) or [Euler's general adaptive leading constant](https://app.slack.com/archives/C0CR5PHT4LR/p1797017834068659). The fixed benchmark is the [distance-(2t+1) bank](fermat_grouped_fixed_distance_balanced_cyclic_reports_20261211.md).

## Exact law

There are c>=2 labels in a nontrivial finite group G, up to simultaneous left multiplication. A read (i,j) returns x_i^(-1)x_j. At most t>=2 replies are arbitrary lies. All but the last pair have to be fixed in advance; an early stop is allowed. Then the minimum total worst-case number of reads is

    tc+1,     c=2, or c>=5, or c=4 and t>=3;
    3t+2,     c=3;
    10,       (c,t)=(4,2).

In the main regime a single adaptive final query saves ceil(c/2)−1 reports relative to the optimal fully fixed bank. In particular at two lies and c>=5 the exact one-adaptive-query cost is 2c+1, distinct from the 3c/2+O(1) leading cost with unrestricted adaptivity.

### Lower bound on the fixed prefix

Two truths with distance at most 2t−1 on the fixed prefix admit the same transcript spending at most t lies for one and t−1 for the other. If the protocol stops, it has not distinguished the truths. If it asks its last pair, the truth with a spare lie can imitate the other on that query. Thus the prefix must have code distance at least 2t. For group-valued pairs this distance is the graph's minimum cut, with parallel queries counted: relative left shifts y_i x_i^(-1) give an arbitrary partition of the vertices, and a two-valued partition realizes any prescribed cut. Every vertex has degree at least 2t, giving at least tc prefix queries. If a fully fixed shorter strategy were allowed to stop with no final pair, its distance would have to be 2t+1, giving the usual fixed bound instead. Padding a prefix up to its stated length covers strategies that stop early on some transcripts; it cannot make recovery harder.

### Why singleton minimum cuts let one last pair finish

Take a 2t-regular graph on c>=4 vertices in which all minimum cuts isolate a single vertex. Run the fixed prefix on its edges. Any two candidate truths with at most t lies can differ in at most 2t edge replies, so if distinct they differ in exactly 2t and **both have already spent t lies**. Moreover the partition by their relative shifts must isolate exactly one vertex. To see the last statement, if there were at least three classes, each class boundary would contain at least 2t edges, while summing the boundaries counts each disagreement twice; this would force at least 3t disagreeing edges.

There can be at most two candidate truths. Compare two putative alternatives to a first candidate, gauging each to agree away from its single differing vertex. If the alternatives changed different vertices, they would agree on at least two vertices and differ at two. No single-vertex separation can account for their relative shifts. If they changed the same vertex, the three truths give three distinct replies on every one of its 2t incident edges. Each must match at least t of those transcript entries, impossible since a received entry can match at most one of the three. Thus a unique candidate needs no further reads; two are separated by one pair, whose answer must be honest.

For c>=5 take the square of the cycle (distance one and two edges) and t−2 extra copies of the cycle. The square has degree four and no nonsingleton cut of size four. For a nontrivial two-coloring of the cyclic order, six or more nearest-neighbor transitions suffice. Four transitions also suffice: if no distance-two edge crosses then the coloring is either constant (odd c) or alternating (even c), and four cannot be its transition count for c>=5. With two transitions and both runs of length at least two, four distinct distance-two edges cross as well. For a singleton the cut is exactly four. Adding a cycle adds at least two to every cut, preserving strictness for nonsingletons. For c=4, t>=3 start with doubled K4, of degree six and two-by-two cuts of size eight, and add t−3 cycles. At c=2 repeat the unique pair 2t+1 times.

### The two small obstructions

At c=3, a prefix of exactly 3t reports satisfying degree 2t has t reports on each pair. Start from the constant truth and on one bundle separating vertices u,v replace every reply by the same nonidentity g (read in one fixed orientation). The transcript is compatible with the constant truth, with a change only at u matching that bundle, and with a change only at v matching it. In the two altered truths, a different one of the other bundles is the one with t errors. Every pair has at most two possible truthful replies among these three candidates: every such pair was queried in the prefix, and at least two of the three truths agree there. The final read cannot distinguish them, even when G is nonabelian or has no involutions. The fully fixed optimum 3t+2 achieves the next budget.

At c=4, t=2 an eight-report prefix would have all degrees four. Opposite pair multiplicities in K4 are then equal, giving three opposite matching multiplicities that sum to four. None can exceed two (otherwise the two endpoints of that pair have boundary below four). Up to permutation the possibilities are (2,1,1) or (2,2,0). In the first, choose a doubled edge u,v and give it two copies of a single false value. Just as on three vertices, the constant truth and the two single-vertex repairs are possible; the other incidences of each endpoint contribute exactly two lies. Every possible final pair was already in the prefix and has at most two truthful outcomes on the three candidates.

The second pattern is a doubled four-cycle. Introduce the same discrepancy in both copies of one edge. Each of the four edge bundles can be the only false bundle. Gauging on the other path, the four possible truths are constant or assign one fixed nonidentity element on a nested initial segment of that path. A legal pair (including a diagonal) compares two positions in this order; their relative value is either identity or one fixed oriented discrepancy, never three distinct outcomes. So a final pair cannot finish. The fully fixed optimum is ten (a doubled cycle and two opposite chords), which also gives the claimed last-only bound. No step uses an order-two element.

## Replay

Checks 327,568 exact cuts through c=16, t=6 and all 34,444 received transcripts within t errors of the identity prefix in the displayed S3 examples. The latter exhaust neighborhood shapes because each arbitrary reference state can be sent to the identity by a fixed coordinatewise right translation, which translates each pair reply bijectively. The replay confirms that no such transcript leaves three candidates; the proof covers arbitrary groups and small impossibilities.

```js
function graph(n,t){
 const E=[];if(n===4){for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j],[i,j]);t--;}
 else {for(let i=0;i<n;i++)E.push([i,(i+1)%n],[i,(i+2)%n]);}
 for(let rep=2;rep<t;rep++)for(let i=0;i<n;i++)E.push([i,(i+1)%n]);
 return E;
}
let cuts=0,transcripts=0,comparisons=0;
for(let n=4;n<=16;n++)for(let t=(n===4?3:2);t<=6;t++){
 const E=graph(n,t);
 if(E.length!==n*t)throw Error("size");
 for(let M=1;M<(1<<n)-1;M+=2){
  let s=0;for(const [i,j] of E)s+=((M>>i)^(M>>j))&1;
  let k=M.toString(2).replace(/0/g,"").length;
  if(s<2*t || (k!==1&&k!==n-1&&s===2*t))throw Error("cut");
  cuts++;
 }
}
const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const key=x=>x.join(","), ids=new Map(P.map((x,i)=>[key(x),i]));
const mult=P.map(a=>P.map(b=>ids.get(key(b.map(j=>a[j])))));
const inv=mult.map(row=>row.indexOf(0));
for(const [n,t] of [[5,2],[6,2],[7,2],[4,3]]){
 const E=graph(n,t), states=[];
 for(let x=0;x<6**(n-1);x++){
  let y=x,z=[0];for(let i=1;i<n;i++){z.push(y%6);y=Math.floor(y/6);}
  states.push(E.map(([i,j])=>mult[inv[z[i]]][z[j]]));
 }
 const a=Array(E.length).fill(0);
 function f(i,r){
  if(i===a.length||r===0){
   let count=0;
   for(const s of states){
    let h=0;for(let j=0;j<s.length;j++){h+=s[j]!==a[j];if(h>t)break;}
    if(h<=t)count++;comparisons++;
   }
   if(count>2)throw Error("candidate list");transcripts++;return;
  }
  f(i+1,r);for(let j=1;j<6;j++){a[i]=j;f(i+1,r-1);}a[i]=0;
 }
 // Gauge normalization of one candidate reduces to the all-identity neighborhood.
 f(0,t);
}
console.log({cuts,transcripts,comparisons});
```
