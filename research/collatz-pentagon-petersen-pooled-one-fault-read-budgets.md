# From an odd polygon to Petersen: exact one-fault pooled merger budgets

**Proved in a pooled-report model.** For hidden scale v on a simple graph with a spanning 2-factor and three report ports at every vertex, suppose every port is either a private report or one shared report for the endpoints of a single edge. At most one report is wrong, no report can be reread. Every report is zero for break class B. For class A at v its three ports are one and the others are zero. For G vertices the exact adaptive budget is **G+2**; the fixed budget is **all ports counted as distinct reports** (so one shared report counts once). This determines the exact numbers below; it is a new observation model, not an improvement to the literal one-bit reads at fixed Collatz aperture.

| Geometry | Hidden scales | Two-port backbone | Third port | Fixed | Adaptive |
|---|---:|---|---|---:|---:|
| Triangle |3| cycle | private |6|5|
| Degree-two diameter-two Moore graph C5 |5| pentagon | private |10|7|
| Degree-three diameter-two Moore graph, Petersen |10| two pentagons | matching, shared |15|12|

Petersen is the graph on the ten unordered pairs of five marks, joined when disjoint. A pair leaves three marks, hence three neighbors, one for each pair of those three. Equivalently use an outer pentagon, an inner pentagram (also a 5-cycle), and five spokes as a perfect matching. This is also the half-index quotient G(10,2)→G(5,2) from the dodecahedral graph: reduce the two indexed rings modulo five, preserving outer step 1, inner step 2, and spokes. The Pythagorean/Platonic analogy is precise at the level of this port model: a degree-two polygon supplies two boundary tests; the cubic Platonic quotient pairs the formerly private third tests without sacrificing independence of the *reports*. The number of Platonic solids is not used as a coding bound.

## Every robust Petersen edge-local labeling is one of these two budgets

Allow any binary function at each incident endpoint and class, not necessarily a shared class label for the two endpoints. As long as off-edge inputs are always zero, and there is one report per edge, correctness against one error forces, at each vertex, opposite classes to differ at all three incident edges. Let r(v) be the number of A responses equal to one at v.

For nonadjacent u,v, opposite classes have disjoint supports, hence their cross distances in the two orders are 3+r(u)−r(v) and 3+r(v)−r(u). Both must be at least three, so r(u)=r(v). The complement of Petersen is connected: in the duad representation its edges connect intersecting duads, the line graph of K5. Therefore r is constant. If an edge had opposite labels at its endpoints, an A input at one end and B input at the other would share that report. The cross-distance would be 3−2=1, impossible. Thus edge labels are necessarily homogeneous. If r=0 or 3 we have the one-class bank with adaptive cost 12. If r=1 or 2 we have the matching-plus-factor split with adaptive cost 15. All valid labelings require all 15 fixed reports. Conversely all four types are robust because opposite class supports are disjoint and of total size three, also for two classes at the same vertex.

## Exact adaptive proof

Query the G edges of the spanning 2-factor. Zero reported ones certify B, since A has two true ones there; two or more ones certify A. If exactly one edge e reports one, a possible A must be at an endpoint of e: otherwise missing its two true 2-factor reports already needs two errors. For either endpoint, the other factor-edge zero already consumes its one possible error, so its third report determines whether that endpoint is still possible. These two additional reports are distinct (no parallel edges or shared private reports). This proves G+2.

Conversely follow the all-zero transcript. B survives, and eliminating every A_v requires two hits at each v. Each query contributes at most two hits, so stopping needs at least G queries. Use the first prefix where B is determined. If it has G queries, all G are pair reports and every v is covered exactly twice. Change only the final report e to a one: B and both A endpoints are still possible, each with its one error spent. Their only remaining true ports are distinct (else a parallel edge to e), and an all-zero continuation must query both. If the first zero-transcript stopping prefix has G+1 queries, its last query is the second hit at at least one v. Changing its answer to one leaves that A_v and B feasible, with both errors spent, so at least one more query is required. A longer zero path is already at least G+2.

The fixed bound is immediate from cross-class distance: every vertex must contribute all three of its unique ports to distinguish A_v from B in one lie. No need to distinguish any two A inputs.

## Interface to actual Collatz bands

Use the [literal band dictionary](https://github.com/eliottcassidy2000/math/blob/e3346d3d4650a495406b4431989df251f8d3fea3/research/collatz-hidden-scale-adaptive-one-bit-error-exact-budget.md). After normalization the three local signals for this construction are A1, A2 and (L1 XOR B), where L1 is a locator and B is the B-only physical bit. The signals are simultaneously one exactly in class A at that band; otherwise all are zero. Their physical inputs are disjoint. For each pair report XOR its two endpoint signals; as at most one band is active this equals OR. A private report uses its single local signal. Thus the pooled construction can literally be computed from the existing bits, without reusing a raw input anywhere. The smaller count charges *one reported pool* as one query. It assumes either pooled hardware or a reliable circuit before the one corrupted report. If computing a pool costs each constituent raw-bit query, or a report is a fault on the entire central cell upstream of every pool, the same budget claim does not follow.

### A contrast: using both homogeneous class labels on Petersen can erase the adaptive gain

Require each edge report to be assigned either class A or class B (both endpoints detect that same class). For any fixed robust assignment the A-degree r must be constant: opposite inputs v in A and w in B have disjoint support and distance r(v)+3−r(w), which must be at least three in both orders. Thus nonmonochromatic assignments split into a perfect matching and its 2-factor. In this split, one class has a single matching report and cannot be eliminated on the all-zero transcript. The other class has exactly two cycle reports and each vertex must be hit twice to eliminate it; the all-zero transcript must read all ten cycle edges. Change the last cycle-edge response to one. At either endpoint the cycle class remains possible with one spent error; the matching class remains possible at every unread matching edge, also with one spent error. An all-zero suffix must now read every still-unread matching edge, so worst-case cost is 15, against 12 for the one-class bank. The orientation of pooling, not just the cubic graph or the number of records, matters.

### Finite cross-check

The following exhaustive one-error recurrence independently verifies the three adaptive thresholds. The no-lie and one-lie masks are x and y; q is the unused report mask.
```js
function opt(n,edges,lim){
const U=(1<<(n+1))-1, A=(1<<n)-1, B=1<<n;
const S=edges.map(e=>e.reduce((m,i)=>m|(1<<i),0));
const memo=new Map();
function go(x,y,q,d){
const z=x|y;if(!(z&A)||!(z&B))return true;if(!d)return false;
const key=[x,y,q,d].join(",");if(memo.has(key))return memo.get(key);
for(let i=0;i<S.length;i++)if(q>>i&1){
const m=S[i], c=U^m, r=q^(1<<i);
if(go(x&c,(y&c)|(x&m),r,d-1) && go(x&m,(y&m)|(x&c),r,d-1)){memo.set(key,true);return true;}
}
memo.set(key,false);return false;
}
return go(U,0,(1<<S.length)-1,lim);
}
for(let n of [3,5,10]) {
  const E=[];
  for(let i=0;i<n;i++) E.push(n<10?[i,(i+1)%n]:i<5?[i,(i+1)%5]:[i,5+(i-5+2)%5]);
  for(let i=0;i<(n<10?n:5);i++) E.push(n<10?[i]:[i,i+5]);
  if(opt(n,E,n+1)||!opt(n,E,n+2)) throw Error("budget");
}
```
