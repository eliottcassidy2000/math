# Sharp additive gap between the physical and one-arc tournament metagraphs

For order n≥3, write L for distance to the maximum-cyclic-triangle layer by physical blue/black complement lines, allowing either color, and D for distance to the same layer by individual arc reversals. The target is any maximizing tournament, not a specified class. Let N be the largest odd integer at most n. Then
```
                    max_T (D(T)−L(T)) = floor(N²/24).
```
For n≥5, the upper bound is attained inside the indiscrete reachability layer, with D=2L at the extremizer. This is a sharp **additive** comparison, not just a multiplicative factor of two. The inputs are the [physical distance theorem](https://github.com/eliottcassidy2000/math/blob/0dee06b84c470a709851f456c88864135502143a/research/heraclitus_blue_black_metagraph_exact_geodesic_to_balanced_peak_20261213.md) and the [direct-transfer comparison of Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/150ce566a50088f558b33eef896d948cd57242b1/marked-tournament-projection/score-balancing-single-arc-distance.md).

## Upper bound: remove the direct moves first

For odd n=2k+1, prescribe every target score as k. For even n=2k, the targets are k and k−1, equally often. Set A=sum(d_v−k)_+, B=sum(k−1−d_v)_+ in even order, so L=max(A,B). By taking the converse we may assume A≥B. If h counts vertices with d_v≥k then A−B=k−h by summing scores, so h≤k. Assign target k to all h such vertices and fill up to k high targets using the other vertices in any way. All donors now have prescribed target k and their total excess is A=L. In odd order the total excess to the unique balanced score vector is also L.

Reverse an arc from a current excess vertex to a current deficit vertex whenever one exists. Each reversal achieves one unit of the prescribed transfer and keeps endpoints on the correct sides of their targets. When these moves run out, let P and Q be the remaining excess and deficit vertex sets, of sizes p and q. If either set is empty the bound follows already. Otherwise all cross arcs point Q→P. Let R be the residual excess, also the residual deficit, so L−R direct moves were made. Remaining transfers take at most two reversals per unit: if a surplus u has no direct arc to a deficit v, and has no two-step arc path to v, then v beats u and every outneighbor of u, contrary to d(u)>d(v). The strict degree comparison follows from the prescribed balanced target interval of width at most one. Reversing both arcs leaves the middle vertex's score unchanged. Therefore D≤L+R.

The score sum of P is at most p(p−1)/2+p(n−p−q), and the score sum of Q is at least q(q−1)/2+pq. In odd order the two bounds give
```
2R ≤ p(n−p−2q) and 2R ≤ q(n−q−2p).
```
Take the inequality corresponding to the smaller size a=min(p,q); then 2R≤a(n−3a). In even order all remaining donors still have target k, while every receiver has target at most k. Hence
```
2R ≤ p(n−1−p−2q) and 2R ≤ q(n+1−q−2p).
```
For p≤q use the first inequality. For p>q, integrality gives p≥q+1 and the second inequality is at most q(n−1−3q). Thus in both cases 2R≤a(N−3a), giving R≤floor(N²/24) by completing the square.

## Construction: two imbalanced blocks with the wrong connecting direction

Choose the integer a nearest to N/6 (for N=3 use a=1). Take three nonempty blocks P, M, Q of sizes a, n−2a, a; orient every cross arc as P→M→Q→P. Use regular internal blocks when the size is odd and near-regular ones when even. These internal choices exist, for example by taking a cyclic regular tournament at odd order and deleting a vertex for even order. Every board in this construction is strongly connected because of the directed cycle of blocks.

All middle scores are at their balanced values, since each middle vertex wins precisely a outside arcs. In odd order the scores of P are at least k, and those of Q at most k. In even order the scores of P are at least k, and those of Q at most k−1. Indeed the means differ from their respective bounds by ±(N−3a)/2 and the internal spread from the mean is at most 1/2. When the bound is 0 at N=3, a=1 so the internal spread is 0. The total excess in P and the total deficit in Q are both
```
L = a(N−3a)/2 = floor(N²/24).
```
For the last equality, the square-completion loss at the nearest integer a is 1/24 if N≡1 or 5 mod 6, and 3/8 otherwise. These are the fractional parts of N²/24.

Every maximizing target must reduce the sum of P's scores by at least L and increase the sum of Q's by at least L, even if targets in even order are reassigned. An edit can contribute positively to both changes only by reversing an original arc P→Q. There are none. At least 2L arcs must therefore change, even allowing some wrong-direction contributions to either sum. The preceding upper bound gives equality. The extremal gap lives entirely in how the transfers can be routed, not in the starting topology.

## Exhaustive small-order control

The replay uses multi-source BFS in the full labelled one-arc cube and the physical distance function from the score list. It matches the closed formula for all labelled tournaments through order seven.

```js
function check(n) {
 let m=n*(n-1)/2, N=1<<m, k=n>>1;
 const d=new Int8Array(n), L=new Int16Array(N), dist=new Int8Array(N).fill(-1), Q=new Int32Array(N);
 let tail=0;
 for(let T=0;T<N;T++){
   d.fill(0);
   for(let i=0,h=0;i<n;i++)for(let j=i+1;j<n;j++,h++)d[(T>>h&1)?j:i]++;
   let A=0,B=0;
   for(const x of d){A+=Math.max(x-k,0);B+=Math.max(k-(1-n%2)-x,0);}
   L[T]=Math.max(A,B);
   if(!L[T]) {Q[tail++]=T;dist[T]=0;}
 }
 let high=0;
 for(let head=0;head<tail;head++){
   const T=Q[head];high=Math.max(high,dist[T]-L[T]);
   for(let h=0;h<m;h++){let S=T^(1<<h);if(dist[S]<0){dist[S]=dist[T]+1;Q[tail++]=S;}}
 }
 const q=n-(1-n%2);
 if(high!==Math.floor(q*q/24))throw Error([n,high]);
 return [n,N,high];
}
console.log([3,4,5,6,7].map(check));
// [[3,8,0],[4,64,0],[5,1024,1],[6,32768,1],[7,2097152,2]]
```
