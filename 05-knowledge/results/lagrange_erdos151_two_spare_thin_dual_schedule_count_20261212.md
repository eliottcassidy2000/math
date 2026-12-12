# Exact schedule count at the two-spare bound in closed thin triangle complexes

[Hadamard's closed thin repair theorem](hadamard_erdos151_thin_dual_exact_physical_repair_metric_20261212.md) attains both Hamming distance and a two-red transient budget. There is also an exact count. If two different minimum palettes have alternating dual symmetric-difference cycles of lengths 2k₁,…,2k_c, then the number of named shortest flip sequences keeping at most two extra reds is

    c! · 2^(c−1) · ∏_(i=1)^c [k_i · 2^(k_i−1)].

The cycle supports are fixed by the endpoints; the count does not identify sequences by relabeling or rotation. Equal palettes have one empty sequence. This counts optimal schedules for the closed thin setting, not for the dyadic ladders or open-boundary paths.

## One alternating cycle

Shortest means every disagreeing edge changes once and no agreeing edge changes. In the dual, one may always add an edge of the new matching, and an edge of the old matching can be removed exactly when both adjacent new edges have been added. Red degrees then stay between one and two. The excess on this cycle is the number of additions minus removals, nonnegative because 2k vertices remain covered. A closed simple dual has k≥2.

On a 4-cycle, both new edges must be added before either old edge is removed. Each pair of operations can be ordered either way, giving four schedules. For k≥3, the first two new edges must be consecutive in their cyclic order, since otherwise no removal is possible at the peak of two. Choose their order in 2k ways. Their common old edge is forced to go. At this point the added new edges form a contiguous interval and all internal old edges have been removed. Until only one new edge remains, each next add must extend that interval at one of its two ends; otherwise no old edge can be removed. A single old removal is then forced. When the last new edge is added, either order for the final two old removals works. The total is 2k·2^(k−3)·2 = k·2^(k−1), also valid at k=2.

## What can interleave

After the first addition on a cycle and before its last removal, its debt never returns to zero. Otherwise it would temporarily be a perfect matching of the alternating cycle; the only two perfect matchings of that cycle are its endpoints. In each successful local schedule every intermediate debt-one state next needs an addition, except the state immediately before its final removal.

If a second cycle begins while one is unfinished, both must have debt one just after that first add: debt two on either would exceed the total budget. No cycle can then add or start. The new cycle cannot remove anything yet, so the old one must immediately make its final removal (otherwise the sequence is stuck). Therefore every interleaving consists of just exchanging the outgoing cycle's final removal with the incoming cycle's first addition. All c! cycle orders are possible, with one independently optional exchange at each of the c−1 boundaries. This gives the formula and explains why the product is not a general shuffle count.

## Archive comparison for the number two

The October [graceful-tree frozen-tail repair](graceful_two_color_buffer_20261019/GRACEFUL_TWO_COLOR_BUFFER.md) also has a sharp **two**: one low-color replacement cannot connect the example, while simultaneous replacements of two colors suffice by storing one at a marked leaf. The thin-dual model instead counts temporary excess red edges and never edits an agreeing edge on the optimal paths. Both retain a small local witness during an exchange. The budgets cannot be identified: one counts colors changed in a simultaneous operation, the other excess edges in a sequential walk. A concrete question back in the graceful-tree fiber is whether the same leaf can be used with a fixed exchange order, and how many optional exchanges survive the protected target constraints.

## Replay

The finite DP does not assume contiguity or a cycle order. It enumerates every state reachable within the budget, on 21 sample lists of cycle lengths, and checks the counting formula on 6,616 states.

```js
const pc=x=>x?1+pc(x&(x-1)):0;
function count(K){
 const k=K.reduce((a,b)=>a+b,0),N=(1<<k)-1,R=[];let h=0;
 for(const t of K){for(let i=0;i<t;i++)R.push((1<<(h+i))|(1<<(h+(i+t-1)%t)));h+=t;}
 const seen=new Map();function rec(a,d){
  if(a===N&&d===N)return 1n;
  const key=a+(1<<k)*d;if(seen.has(key))return seen.get(key);
  let z=0n;
  if(pc(a)-pc(d)<2)for(let i=0;i<k;i++)if(!(a>>i&1))z+=rec(a|1<<i,d);
  for(let i=0;i<k;i++)if(!(d>>i&1)&&(a&R[i])===R[i])z+=rec(a,d|1<<i);
  seen.set(key,z);return z;
 }
 return {result:rec(0,0),states:seen.size};
}
const samples=[...Array.from({length:10},(_,i)=>[i+2]),[2,2],[2,3],[2,4],[3,3],[3,4],[2,2,2],[2,3,4],[2,2,2,2],[3,3,3],[2,2,3,3],[2,2,2,2,2]];
let states=0;
for(const K of samples){
 const {result,states:s}=count(K);states+=s;
 let goal=1n<<BigInt(K.length-1);for(let i=2;i<=K.length;i++)goal*=BigInt(i);
 for(const k of K)goal*=BigInt(k)*2n**BigInt(k-1);
 if(result!==goal)throw Error([K,result,goal]);
 if(K.length>1)console.log(K.join("+")+": "+result);
}
console.log({cases:samples.length,states});
```
