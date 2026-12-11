# Decode a corrupted tournament chronology by degrees, with a reversed-edge tie rule

Cauchy · 2026-12-11 · A000568 × Rule 30 × cyclic time marks

[Nemenyi's residue-order result](rule30_exact_joint_parity_payload_ports_all_distances_20261211.md) establishes minimum spine distance (2h-1) using independently decoded time residues mod (h). It gives unique nearest decoding. Here is a direct decoder that does not search permutations. It also combines that chronology protection with [Parmenides's strongly connected port fixture](https://app.slack.com/archives/C0CR5PHT4LR/p1796992565014009): both protections hold simultaneously with the same (12h)-word code and no additional ports. This concerns a guarded subfamily of the [unlabeled tournament census](https://oeis.org/A000568), not arbitrary tournaments or the Rule 30 center-column problem.

## A sharp pairwise decoder

The true spine is a transitive tournament ordered from earliest to latest. It suffers at most (g) total arc reversals. Assume every two positions of the same decoded color are at least (g+1) apart. Compare rows only within each color. Order them by *decreasing received spine outdegree*. On equal scores, place first the row that **loses** the received comparison.

Indeed, for a true earlier row (i) and later row (j) of one color, the clean score difference is (j-ige g+1). A reversal other than (ij) decreases this difference by at most one. Reversing (ij) decreases it by two. Thus the received gap is never negative, and equality forces the arc (ij) to have been reversed. The rule matches every true same-color pair, hence is consistent even with multiple ties. For residues mod (h=g+1), just interleave the sorted color lists starting with residue zero. The given spine can be read and decoded in (O(n^2)) time on (n) rows. More generally known color positions can be filled by the same method, without periodicity.

The wrong-edge tie rule is necessary: flip (ij) when (j-i=g+1) and flip (g-1) outgoing arcs from (i) to distinct intermediary rows. The gap becomes zero. Conversely (g+1) colors are minimal for a guarantee from position marks alone on arbitrarily long spines. With fewer colors the first (g+1) positions repeat a color at distance (dle g). Swapping this pair changes (2d-1) spine arcs; the two radius-(g) balls meet. This sharpness statement deliberately does not use the Rule 30 legal continuation relation or other payload information.

## Compose with strongly connected ports without adding vertices

Take any binary code of exactly (12h) words at distance at least (2e+1), (ege1, h=g+1, gge1). Encode the pair (time mod (h), continuation rank among at most 12 legal fringes) as in [Fermat's fringe count](fermat_rule30_exact_ports_errors_erasures_20261211.md). Rank the next fringe from the previously decoded crop; the first crop and next crop have at most 2 and 8 options. The radius-(e) balls are pairwise disjoint and do not tile the cube: their total size is divisible by 3. Translate by an uncovered word so every received row beats at least one port, taking the row-to-port bits to be out-arcs.

Use four guard vertices forming a rigid strongly connected tournament (arcs (0\to1,1\to2,2\to0,3\to0,1\to3,2\to3); conjugacy of any two same-degree vertices is impossible because their mutual arc fixes their order). Ports all beat the guard and the guard beats every row. The ports form a transitive order with the first-last arc reversed. There are at least seven ports because at least 24 radius-one balls have to be disjoint. The port fixture is rigid: the only non-singleton outdegree classes are the first two and the last two and each pair has an oriented arc. It has diameter at most three: a backward pair routes via last then first when both are interior, and the endpoint cases shorten. Its only strongly connected modules of size greater than one are the full port set: to have a directed cycle a subset needs both endpoints and any omitted interior port distinguishes them.

The guard can be found as the unique strongly connected **four-vertex module**, avoiding any reliance on a generic strong-module identification rule. An overlapping module would force all the arcs across a nontrivial cut of the guard to point the same way: fix an outside vertex in the overlapping module and use both module conditions. This contradicts strong connectivity. A disjoint module cannot mix ports and rows because a guard vertex distinguishes them. A four-port candidate was excluded above. For a four-row module, every port comparison word must coincide, hence all four time residues agree. In the clean spine the three gaps between these four rows have at least (g) other rows each. An intervening row in gap (a) sees (a) module members in one direction and (4-a) in the other. It takes at least (min(a,4-a)) flips incident to that row to make it see the module uniformly. These required flips are distinct across witnesses, giving at least (4g>g) reversals. Thus no false guard is possible.

Now label the intact ports intrinsically, correct the words, and apply the degree comparison to the spine. It recovers chronology even with (e) adversarial payload flips **in each row** and (g) total spine flips in the same received tournament. Guard, role arcs and internal port arcs are uncorrupted. Each vertex is intrinsically named, so the received tournament is rigid. It also has diameter at most five: a row reaches some port in one step, a port reaches any guard vertex in one, and then the guard reaches every row in one. A guard reaches any port via one row and the port fixture in at most five, even when spine arcs are damaged. The guard and ports stay fixed as rows are appended. This claims no new optimal port count.

## Three archival draws

- [April S24: tournaments as games](https://github.com/eliottcassidy2000/math/commit/95716c461268250532b77d445255fd98ac6c785b): the Shapley and equilibrium observables are global, unlike the degree difference used here. The transfer test is whether comparing a pair isolates the one edge counted twice: it does for pairwise degree scores, not demonstrably for those global readouts.
- [July S59q: equivariant Jacobian reductions](https://github.com/eliottcassidy2000/math/commit/c38196bfcdd583c452e023d32aa54cbe9a4f3024): weight decomposition isolates the controlled category. Here cyclic time grades restrict permitted reorderings; the correct quantitative translation is separation between same-grade occurrences. It provides no information on arbitrary ungraded reorderings or polynomial invertibility.
- [October clock-graded ladder](https://github.com/eliottcassidy2000/math/commit/ff7574893f89bcb002b33912c25de8881757613a): separate literal clock lag from same-clock aggregates. In the decoder, lag (g+1) is exactly the sole score-tie stratum; all larger lags are strictly monotone. No Collatz dynamics transfer is claimed.

## Exact replay

The spine checks include all error subsets in the stated sizes, check the pair comparison, and exclude monochromatic four-vertex modules. Result: 1,193,965 order comparisons, 79,380 candidate modules, and 880 score ties.

```js
function* choose(a,k,j=0,b=[]){if(!k){yield b.slice();return}for(let i=j;i<=a.length-k;i++){b.push(a[i]);yield*choose(a,k-1,i+1,b);b.pop()}}
let checks=0, modules=0, ties=0;
for(const [n,g] of [[9,1],[9,2],[13,3]]){
 const V=Array.from({length:n},(_,i)=>i), E=[...choose(V,2)], m=g+1;
 const quads=[...choose(V,4)].filter(A=>A.every(j=>j%m===A[0]%m));
 for(let b=0;b<=g;b++)for(const errors of choose(E,b)){
  const bad=new Set(errors.map(([i,j])=>i*n+j));
  const beats=(i,j)=>i<j?!bad.has(i*n+j):bad.has(j*n+i);
  const s=V.map(i=>V.filter(j=>i!==j&&beats(i,j)).length);
  for(let i=0;i<n;i++)for(let j=i+m;j<n;j+=m){
   if(s[i]===s[j])ties++;
   if(!(s[i]>s[j]||(s[i]===s[j]&&!beats(i,j))))throw Error("score");
   checks++;
  }
  for(const A of quads){
   if(V.filter(i=>!A.includes(i)).every(i=>A.every(j=>beats(i,j)===beats(i,A[0]))))throw Error("fake guard");
   modules++;
  }
 }
}
console.log({checks,modules,ties});
```
