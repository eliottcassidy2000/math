# Four depth-37 extremal triangles: exact packing in physical coordinates

**FINITE-EXACT, with an unconditional separation corollary for actual consecutive primes.** The [gap-disjoint result](https://github.com/eliottcassidy2000/abstract-structures/commit/c6b42c246733cae4083a4d662e12aae7da6ad54c) concerns four marked templates, not every bad window. Keeping the absolute head residue, as in [the archive's prime-deletion block card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-prime-deletion-blocks-lifted-faces.md), buys a much stronger physical exclusion. The [mod-105 seam method](https://github.com/eliottcassidy2000/math/commit/5cc14bc722cff30b5370abb4b09c12f0d94022ce) motivates distinguishing a bounded-gap tape from a packing that allows arbitrary spacer gaps.

For a template w, let S be the partial sums of the half-gaps w_i+1, starting at zero. Use half-coordinates: the physical odd point is 2x−M for an odd wheel product M. Thus physical coprimality to M means every x+s is a unit. Each of the seven primes 3,5,7,11,13,17,23 leaves exactly one legal start residue for each template. Their product is P=5,870,865. In the order of the replay, the four half-coordinate intervals in one P-cell are:
- A: [3,430,873, 3,430,981]
- B: [3,430,871, 3,430,981]
- C: [2,439,884, 2,439,992]
- D: [2,439,884, 2,439,994]

An A/B pair and a C/D pair are mutually exclusive. In a tape their physical intervals would overlap in interiors, which by the inherited mod-23 join theorem cannot happen (C and D also cannot occupy the same start). All other pairs in or between P-cells are disjoint and compatible on the base wheel. In particular any two such windows in the sequence of actual consecutive primes starting above 23 are at least **1,981,974 physical units apart** from start to start: their half-coordinate start gap is at least 990,987. This is a consequence for occurrences, not a guarantee that any occur. The bound is attained for the seven-prime wheel by placing C then B and bridging with a single large allowed spacer; that is not an assertion about primes.

## Exact lifting without enumerating the full period

For an extra prime q and template j, let K_j(q) be the shifts k mod q for which the window beginning at A_j+kP passes its q test. The shift k must be **the same for competing templates in one bundle**. CRT independently counts the four individual template possibilities and the two pair intersections: at each q multiply the four |K_j(q)| and the two |K_i(q)∩K_j(q)|, respectively. Sum the former products and subtract the latter. This gives the exact maximal number of windows in a wheel period, even for a nonperiodic tape: at most one can be chosen in each occupied bundle, and selecting one and joining by single spacers gives a periodic extremizer whenever spacers have no cap. A spacer introduces no extra tested interior points.

| Extra primes through | Half-coordinate period | Maximum windows per period |
|---|---:|---:|
| none | 5,870,865 | 2 |
| 19 | 111,546,435 | 4 |
| 29 | 3,234,846,615 | 16 |
| 31 | 100,280,245,065 | 80 |
| 37 | 3,710,369,067,405 | 780 |

The resulting bounds also hold for actual consecutive primes starting above the largest tested prime. CRT extremizers need not be consecutive primes or remain under a uniform global gap cap. Neither statement addresses the prime-2 edge. The usable next question is whether a larger family of hot triangles has **joint head collisions** at the prime-2 boundary, rather than whether these isolated four templates are sufficient.

## Exact replay
```js
const W=["01013212232221202108701231012322212312","21013212232221202108701231012322212312","21321222321013210780120212223221231010","21321222321013210780120212223221231012"], P=5870865;
const S=W.map(w=>{let x=0;return [0,...[...w].map(g=>x+=+g+1)]});
const A=[3430873,3430871,2439884,2439884];
const allowed=(p,x,j)=>S[j].every(y=>(x+y)%p);
for (let j=0;j<4;j++) for (const p of [3,5,7,11,13,17,23]) {
 const R=Array.from({length:p},(_,k)=>k).filter(k=>allowed(p,k,j));
 if(R.length!==1||R[0]!==A[j]%p) throw Error('base residue');
}
let T=[1,1,1,1,1,1], M=P;
for (const p of [19,29,31,37]) {
 const C=A.map((a,j)=>Array.from({length:p},(_,k)=>k).filter(k=>allowed(p,a+k*P,j)));
 const c=[...C.map(s=>s.length),...[[0,1],[2,3]].map(([i,j])=>C[i].filter(k=>C[j].includes(k)).length)];
 T=T.map((t,i)=>t*c[i]); M*=p;
 console.log(p,M,c,T[0]+T[1]+T[2]+T[3]-T[4]-T[5]);
}
```
