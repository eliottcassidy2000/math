# Metric closure preserves noisy reads, but hiding intermediate vertices need not

The [weighted triangle](https://github.com/eliottcassidy2000/math/commit/3293ffd610882ba732a9f3c7c277a9be7d3796a3) shows that choosing a read path can help with lies. The [arbitrary-graph odd-cut theorem](https://github.com/eliottcassidy2000/math/commit/5f5a925dc1045369f436aa6b70d6043e8659e58d) solves weighted fixed reads and unit-price adaptive reads. Here is the boundary between a safe metric compression and an unsafe one.

Use a positive-weight undirected graph. A vertex carries an unknown binary label (one ground label can be known), an edge read is its endpoint XOR, and up to e replies may lie. The target is a nonconstant XOR on an even-cardinality terminal set T, including ground if needed. Let tau be its minimum T-join cost and A_e the optimal adaptive worst-case price.

## 1. The complete marked metric is the exact invariant of all read tasks

For graphs on the same named vertex set, the adaptive and fixed costs for every target, every e, are identical whenever their all-vertex shortest-path metrics agree. In particular adding the full metric closure changes nothing.

To simulate a single read of uv, buy one fresh read on every edge of a shortest uv path and XOR them. Intermediate labels cancel exactly. A wrong simulated reply consumes at least one physical lie; simulated calls use separate physical replies even when they share an edge. Thus any valid decision tree remains valid with no larger budget. Simulate one graph in the other and reverse to get equality; the argument also preserves the nonadaptive mode. Conversely, if all target costs agree at e=0, the two-terminal targets recover every pairwise distance (a minimum two-terminal join is a shortest path), including which pairs are disconnected. Thus equality of all named-target costs for all allowances is equivalent to metric equality. It is the *full* metric, not just distances between the terminals of one task.

## 2. Erasing intermediate vertices changes the weighted adaptive problem

For two terminals u,v at distance 2, compare one edge of price 2 with a two-edge path with each edge priced 1. The induced metric on the two terminals and fixed-read cost 4e+2 coincide. The direct-edge adaptive cost is 4e+2 by a balanced two-tape adversary. The path costs 3e+2 by the unit-price theorem, since its join has length 2. Adding a price-2 shortcut to the *uncompressed* path cannot improve it by part 1, but deleting access to the middle vertex raises the cost by e.

There is an arbitrarily large multiplicative distinction at a fixed positive e. Replace one edge priced m by m serial unit edges with fresh named internal vertices. The two-terminal metric and fixed cost stay the same, but adaptive price changes from (2e+1)m to (e+1)m+e. The ratio tends to (2e+1)/(e+1), and the absolute increase under compression grows as e(m-1).

## 3. Refinement has an exact limiting price

An edge subdivision replaces an edge by a path with positive prices of the same total and new internal labels, none of which are terminals. It keeps all original distances. It also keeps tau: an internal degree-two nonterminal of any T-join forces both or neither of its two edges; expand or contract each whole subdivided path. Fixed noisy price therefore remains (2e+1)tau. Adaptive price cannot increase, by the fresh path simulation.

For any epsilon>0, subdivide until the maximum new price is <=epsilon and run the sequential majority-and-budget update on a cheapest join. With remaining allowance h, a query block stops at h+1 copies of one answer; the witnessed minority reports are exact lies and reduce the remaining budget. The block's price is at most (e+1) times its edge's price plus its minority count times epsilon. The minority counts sum to at most e. On the other hand the all-zero path of *any* strategy must buy at least e+1 crossings of every T-odd cut: otherwise the opposite tape could still explain its transcript. The scaled [Edmonds–Johnson T-join dominant](https://doi.org/10.1007/BF01580113) prices that prefix at (e+1)tau. Hence
```
(e+1)tau <= A_e(refinement) <= (e+1)tau + e epsilon.
```
Thus the infimum under arbitrary refinement is exactly (e+1)tau. If prices are positive integer multiples of a common quantum q, subdividing into q-price pieces gives the **exact** cost (e+1)tau+eq by the uniform-price adaptive theorem. This interpolates between a marked discrete read bank and its arbitrarily fine refinement without treating hidden labels as expensive terminal reads.

Example: the original (5,2,6) triangle has tau=6, adaptive cost 10e+6 and fixed cost 12e+6. Unit-price subdivisions keep its original metric and fixed cost but make its adaptive cost 7e+6; allowing arbitrary refinements gives infimum 6e+6. These are observation games, not claims about which prime gaps can be independently edited.

## Small exact replay

```js
function optimum(n,Q,T,e){
 const parity=x=>{let z=0;for(;x;x&=x-1)z^=1;return z};
 const tapes=Array.from({length:1<<(n-1)},(_,i)=>i<<1), cache=new Map;
 function go(a){
   const key=a.join(",");if(cache.has(key))return cache.get(key);
   let possible=0;
   for(const x of tapes){let bad=0;for(let j=0;j<Q.length;j++)bad+=a[2*j+1-parity(x&Q[j][0])];if(bad<=e)possible|=1<<parity(x&T)}
   if(possible!==3)return 0;
   let best=Infinity;
   for(let j=0;j<Q.length;j++)if(Math.max(a[2*j],a[2*j+1])<=e){
      let b=a.slice(),c=a.slice();b[2*j]++;c[2*j+1]++;
      best=Math.min(best,Q[j][1]+Math.max(go(b),go(c)));
   }
   cache.set(key,best);return best;
 }
 return go(Array(2*Q.length).fill(0));
}
function ck(b,m){if(!b)throw Error(JSON.stringify(m))}
let checks=0;
for(let e=0;e<=4;e++){
 ck(optimum(2,[[3,2]],3,e)===4*e+2,e);
 ck(optimum(3,[[5,1],[6,1]],3,e)===3*e+2,e);
 ck(optimum(3,[[5,1],[6,1],[3,2]],3,e)===3*e+2,e);
 checks+=3;
}
for(let e=0;e<=2;e++){
 ck(optimum(3,[[5,5],[6,2],[3,6]],3,e)===10*e+6,e);checks++;
}
console.log({checks});
```
