# A de Bruijn transport bound improves the stride-overlap gap

[Euler's multistride overlap obstruction](https://github.com/eliottcassidy2000/math/blob/d1a11ef88698f8aca19e4228dd11a2c34d085dea/research/euler-gilbreath-overlap-word-balance-gap.md) keeps the boundary word at each admissible lag. Keeping the **whole overlapping graph** gives a sharper universal obstruction. For width 8 and stride 2, its leading coefficient is **143/128**, versus 7/8 from the lag-two support obstruction. Moreover this coefficient is sharp in the relaxation allowing randomized tapes with fixed initial visible vertex. Deterministic attainment remains open.

## A finite-parameter graph-distance certificate

Vertices are binary words of length d−m. An edge is a d-bit word, directed from its overlap prefix to its overlap suffix. Any actual sliding tape is a path; let P be its geometric discounted edge law, U uniform on edges, u uniform on vertices, and L,R the two endpoint maps. Take δ=1−q. With v the initial vertex, the exact overlap equation is
```
(L−qR)P = δ δ_v,       (L−qR)U = δ u.
```
Put f(w)=dist(v,w) in the underlying *undirected* graph, and let H be its diameter. The test on an edge is g=f(tail)−q f(head). The distance changes by at most one on a single edge. Therefore g≥−q and g≤1+(1−q)(H−1): if the distance increases from head to tail by one, the head is at most H−1 away; otherwise use g≤(1−q)H. Taking the difference of test means gives
```
TV(P,U) ≥ (1−q) E_u dist(v,w) / [2+(1−q)(H−2)].
```
This uses the same initial vertex for all routes, not independent extremizers for the individual projected lags. The same inequality applies to averages of paths that start at this fixed vertex.

For d=8,m=2 group bits in pairs; the graph is the order-three de Bruijn graph on four symbols, of diameter three. Counts of vertices at distances 0,1,2,3 depend only on the starting equality pattern:
```
000 : (1,6,21,36)
001 : (1,8,27,28)
010 : (1,7,25,31)
011 : (1,8,27,28)
012 : (1,8,30,25)
```
These finite counts follow by the breadth-first search below. Their minimum distance sum is 143, attained at a start using three distinct symbols. Consequently **every** tape obeys TV≥143(1−q)/[64(3−q)].

```js
const rows=[];
for(const v of [0,1,4,5,6]){
 const d=Array(64).fill(-1), queue=[v];d[v]=0;
 for(let i=0;i<queue.length;i++)for(let b=0;b<4;b++)
  for(const w of [(queue[i]%16)*4+b,16*b+Math.floor(queue[i]/4)])
   if(d[w]<0){d[w]=d[queue[i]]+1;queue.push(w);}
 rows.push(Array.from({length:4},(_,j)=>d.filter(x=>x===j).length));
}
if(JSON.stringify(rows)!=="[[1,6,21,36],[1,8,27,28],[1,7,25,31],[1,8,27,28],[1,8,30,25]]")throw Error(rows);
```

## Sharpness in the randomized relaxation

Fix a starting vertex with pattern 012. Send one unit of vertex mass from it to the uniform law along undirected shortest paths (mass 1/64 per vertex), and on each physical edge record the signed flow in its directed orientation. Let this edge vector be z; then (L−R)z=δ_v−u and ||z||₁≤143/64. Reversing the word and simultaneously interchanging the first and last symbols of v is an edge-reversing graph symmetry fixing v. Average z with the **negative** of its transported copy under that symmetry. Divergence stays the same, ||z||₁ does not increase, and the signed sum of edge coordinates becomes zero. The distance test at q=1 proves equality ||z||₁=143/64.

On zero-sum edge vectors, L−R surjects onto zero-sum vertex vectors: route divergences along graph paths, then subtract a multiple of a fixed loop to zero the edge sum. Let B be any right inverse on these finite-dimensional spaces. Since (L−qR)B=I+δ RB, for q sufficiently near one it has a boundedly invertible correction. In particular there is a nonnegative unit edge law
```
P_q=U+δ z−δ² B(I+δ RB)^(-1) Rz
```
satisfying the exact overlap equation; positivity follows from strict positivity of U and small δ. It has TV(P_q,U)=δ·143/128+O(δ²). For realization, use transition probabilities out of each vertex proportional to its outgoing edge weights in P_q. The normalized discounted occupancy vector of this random path from v is P_q: its vertex occupancy solves the displayed equation, and the discounted balance equation uniquely determines it since q<1. This is a distribution over actual paths, not an individual deterministic path. The lower bound and sharpness in the relaxed model therefore separate two precise tasks.

The [prime-ending conserved current](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) motivates the signed divergence, the [Camion–Busch tournament ledger](https://github.com/eliottcassidy2000/math/blob/af093952a4685dd06362b8536a220ceb92c7cc20/05-knowledge/results/camion_busch_gaps_polyhedra_collatz_20261002.md) motivates keeping specific shared vertices, and the [named free-tape simplex repair](https://github.com/eliottcassidy2000/math/blob/e1d795fb9d17e8ce4b8a09e0ceefaae8d76b3088/research/gilbreath-weight-drop-simplex-exact-covering-radius.md) makes clear why address-wise free operations do not automatically obey the overlap constraint. The obstruction is universal for tapes, while sharpness here is only randomized and does not imply prime attainment.

## Closed form for every block alphabet at the same overlap depth

For d=4m and stride m, use A=2^m symbols, one per m-bit block. The preceding first-variation argument now gives the exact randomized leading coefficient for every A≥2. It equals
```
5/8                              if A=2,
(3A³−2A²−5A+3)/(2A³)             if A≥3.
```
It is a universal lower coefficient for deterministic tapes; more exactly replace the denominator 2A³ in the latter formula by A³(3−q) and multiply by 1−q, and in the binary case use numerator 10 with the same replacement.

For a start abc and target written as a string, the set of words at distance at most two is the union of two coordinate planes c** and **a, the two lines *bc and ab*, the one-step lines bc* and *ab, and the start itself (already in the union of the two-step lines). The two planes have total 2A²−A. Outside these planes the last four lines add respectively:
```
start pattern    outside-plane words     distance≤1 counting start
aaa                       0                       2A−1
aab or abb                3A−4                    2A+1
aba                       2A−3                    2A
abc                       4A−5                    2A+1
```
For instance with all letters distinct, the four lines each lose one point to the planes; only the two two-step lines meet outside the planes, at the start. For aab (and its reversal), one line lies in a plane, each of the other three loses one point, and only the start is duplicated. For aba, both two-step lines lie in the planes and the two one-step lines meet once outside. For aaa all four lines lie in the planes. As distance is at most three, the distance sum is 3A³−1 minus the two cumulative counts at radii one and two. It is minimized by the distinct pattern if permitted, otherwise by aab or abb. For A≥3 the reversal-plus-letter-swap argument is unchanged.

For A=2, at entrance 001 route equal masses to the eight binary vertices along these shortest paths (an edge is taken in its indicated existing orientation, with minus meaning traversal against a forward edge):
```
000: 001→000 (−)       001: empty
010: 001→010 (+)       011: 001→011 (+)
100: 001→100 (−)       101: 001→010 (+)→101 (−)
110: 001→100 (−)→110 (−)
111: 001→011 (+)→111 (+)
```
Their signed lengths sum to zero and their total lengths sum to ten. Thus the graph-distance LP is sharp here too, by the same corrected randomized realization. Compare [Shannon's general signed-flow first variation](https://github.com/eliottcassidy2000/abstract-structures/blob/75d0b0b395724d988847bb658b2e940210b0c8ce/abstract-concepts/shannon-gilbreath-discounted-convex-hull-first-variation.md) and [Euler's deterministic obstruction in the smaller overlap chart](https://github.com/eliottcassidy2000/math/blob/main/research/euler-gilbreath-exception-discounted-flow-deterministic.md). Exact convex-flow coefficients do not settle individual paths.
