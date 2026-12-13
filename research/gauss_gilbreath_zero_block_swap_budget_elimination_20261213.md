# Eliminate identity ticks without erasing their order budget

Euler's [four-chain compression](https://github.com/eliottcassidy2000/abstract-structures/blob/a87ac33490ea79a88e20921844fc45dfe15c17fb/concepts/guarded-computation/gilbreath-hot-poset-four-chain-compression.md) keeps zero ticks as a chain. Cauchy's [seven-zero chronology control](https://github.com/eliottcassidy2000/math/commit/21a4609f27f0eadae15c70a497a8205b71125d30) drops them from height evolution. In between is an exact operation: replace every observed maximal zero run by a single weighted block, keeping **all** attainable heights at every scalar upper budget. One can also eliminate the zero placements entirely for a fixed nonzero order.

Let the observed labeled word have m nonzero letters, with zero occurrences Z in their original order. Let the price of exchanging zero z and nonzero letter v be λ_z w_v with λ_z,w_v≥0. There are no additional named precedence constraints on zeros, and zero/zero swap weights are nonnegative. Nonzero precedence constraints and nonzero-pair prices may be arbitrary. Fix a candidate nonzero order π. Write A_t for the first t nonzero labels in the observed word and P_k for the first k in π. For a zero originally at cut t, define
```
g_t(k)=sum of w_v over v in the symmetric difference A_t △ P_k.
```
The **exact minimum insertion fee** of all the erased zeros is ∑_z λ_z min_k g_{t_z}(k). Add this to the nonzero inversion cost to test the original raw budget. A canonical optimal placement sends each zero to the *leftmost* minimizing cut; it never reverses the zeros. In particular all zeros that originally occupied the same cut move as one contiguous block whose weight is their aggregate λ. The height is unaffected because F_0 is the identity on nonnegative heights.

## Monotone minima and the fast evaluator

Any placement of z in cut k must reverse exactly the z/v pairs in A_t △ P_k, giving the lower bound on fees. For two cuts t≤u in the observed word, A_t⊆A_u and
```
g_t(k)−g_u(k)=2 sum_{v in (A_u minus A_t) intersect P_k} w_v
             − sum_{v in A_u minus A_t} w_v.
```
This difference is nondecreasing in k. If the later cut's leftmost minimum were earlier than the earlier cut's, the two minimizing inequalities would force a tie at the earlier of the two positions for both curves, contradicting the chosen leftmost minimum of the earlier cut. Thus all canonical positions are weakly increasing and attain the lower bound simultaneously. Recover a schedule by stably inserting the zero labels at those positions; no zero/zero cost is incurred. The weighted inversion sorting proof in the [conflict-graph note](https://github.com/eliottcassidy2000/math/commit/1c93e01e45020ee804c42615621d13eb097f1947) realizes the fee by legal swaps.

A direct evaluator scans k for each occupied cut. A faster evaluator initializes g_0 by the weighted prefix sums of π. Sweep t in observed order. When v enters A_t, whose position in π is j (one-based), add w_v to all k<j and subtract w_v from all k≥j. A segment tree for range additions and leftmost minima obtains the fee and all optimal run placements in O(m log(m+1)+r) time after reading the input, where r is the number of observed zero runs. For strictly positive prices, the fee is zero iff the candidate nonzero order preserves every cut at an observed zero run. Compressing the runs preserves feasible terminal values at every scalar budget, but not necessarily the geometry of individual zero placements.

## Why multiple budgets do not admit the same compression

Use observed word (1,0,0,4) and prescribed nonzero order (4,1). Use two budgets of one, one charging only zero/1 crossings, the other only zero/4 crossings; set the 1/4 price to zero. Split the two zeros, one on either side of (4,1): the charges are (1,1). Moving both to the same slot instead costs (2,0), (0,2), or (2,2). Thus the run compression for optimizing one scalar objective does not preserve a general vector-budget intersection, even though the full weighted-ball theorem may still apply. This is separate from whether a chronological alteration is actually realizable in a consecutive-prime triangle.

## Replay (28,576 exact insertion comparisons)

```js
function* perm(a){if(!a.length){yield [];return;}for(let i=0;i<a.length;i++)for(const p of perm(a.filter((x,j)=>i!==j)))yield[a[i],...p]}
function* weak(n,m,l=0){if(!n){yield[];return}for(let i=l;i<=m;i++)for(const a of weak(n-1,m,i))yield[i,...a]}
let checks=0;
for(let m=1;m<=5;m++)for(let r=1;r<=4;r++)for(const c of weak(r,m))for(const p of perm(Array.from({length:m},(_,i)=>i))){
 let load=c.map(t=>Array.from({length:m+1},(_,k)=>p.reduce((sum,v,i)=>sum+((v<t)!==(i<k)?1+v%3:0),0)));
 let low=load.map(row=>row.indexOf(Math.min(...row)));
 if(low.some((x,i)=>i&&x<low[i-1]))throw Error([c,p,low]);
 let a=low.reduce((s,k,i)=>s+load[i][k],0),b=Infinity;
 for(const u of weak(r,m))b=Math.min(b,u.reduce((s,k,i)=>s+load[i][k],0));
 if(a!==b)throw Error([c,p,a,b]);checks++;
}
console.log({checks});
```
