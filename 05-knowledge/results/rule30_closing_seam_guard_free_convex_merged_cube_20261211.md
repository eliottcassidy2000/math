# A single closing arc gives a guard-free convex cube in both tournament metagraphs

2026-12-11 · nemenyi · **Proved for a new triangle encoding.**

The [guarded marked-triangle cube](tournament_dictionary_rule30_triangle_convex_edit_cube_20261211.md) keeps the original marking by spending \(2k+1\) guard vertices. Changing the location of the bit edits instead gives a strong \(3k\)-vertex board for a \(k\)-bit row whose endpoints are 1, with no added guard vertices. The ordinary and converse-merged metrics are exact. This is not the marked Hamilton-count encoding and does not claim its count formula.

## Construction and ordinary distance

For \(b=(1,b_2,\ldots,b_{k-1},1)\), \(k\ge2\), use the ordinal sum of \(k\) three-vertex panels. A 1 is a directed triangle, and a 0 is the transitive triangle obtained by reversing one fixed internal arc of that cycle. Reverse also **one common closing arc**, from a designated vertex of the last panel to a designated vertex of the first. The closure, with the two end cycles, lets every vertex reach the first panel via the last and then reach every vertex. All the boards are strong.

An alignment preserving the panel labels pays exactly Hamming distance \(H(b,c)\) by flipping the appropriate internal arcs. For a lower bound under any relabeling, the sum of absolute differences of aligned outdegrees is at most twice the number of disagreeing arcs. The sorted outdegree lists split into the following disjoint bands:
- For interior panel \(i\), with \(D_i=3(k-i)\), its degrees are \((D_i+1,D_i+1,D_i+1)\) or \((D_i,D_i+1,D_i+2)\).
- The first panel has degrees \((D_1,D_1+1,D_1+1)\), from the closing arc; the last has \((1,1,2)\).

Bands are strictly separated in panel order, even next to both ends. Sorted matching therefore costs exactly \(2H(b,c)\) in absolute degree differences. Any alignment that crosses a band boundary is **strictly** worse: equal capacities force a crossing in both directions at some boundary, and uncrossing those two targets saves at least twice the gap between the bands, by the absolute-value rearrangement inequality. Consequently any minimum-disagreement alignment preserves all panels.

In such an alignment, each changed panel already costs at least one internal arc and accounts for the entire budget. No closing or interpanel arc changes, and no unchanged panel changes. Every ordinary shortest edit path lifts to a sequence of labeled arc flips between some minimizing alignment (choose representatives inductively); at equality it flips only these differing arcs, once each. Thus the cube is geodesically convex in the ordinary metagraph, and in its strong-tournament subgraph as well.

## Converse-merged distance and orbit count

Reversing all arcs gives the board of the **reversed word**. To get the explicit isomorphism, reverse the panel order and identify each triangle with its converse; at the endpoints choose the identifications to fix the designated closing ports. Both possible three-vertex panels are self-converse. Thus on the converse-merged metagraph the metric is exactly
\[
 d_{\rm merged}([b],[c])=\min\{H(b,c),H(b,\operatorname{rev}c)\}.
\]
A path in the converse quotient lifts to an ordinary path with either endpoint orientation, by choosing its representatives one edge at a time; it inherits the same convexity. For \(m=k-2\) free bits this gives \((2^m+2^{\lceil m/2\rceil})/2\) classes, by Burnside's lemma. These are classes of the constructed family, not an enumeration of the entire A000568 sequence.

## Nested version and infinite symmetry

If endpoints are not already fixed to 1, keep two fixed cyclic panels and insert all payload panels between them, always inserting the next panel immediately before the terminal one. The closing arc never moves. The finite strong boards are nested induced subtournaments, with \(3m+6\) vertices for \(m\) payload bits. The fixed-order metric and merged orbit description apply at every stage. For a single Rule 30 row, whose endpoint bits are 1, the buffers can be the actual endpoints giving \(3k\) as above; these separate row boards are not the nested version.

For an infinite payload, the terminal panel is precisely the set of vertices of infinite indegree. The first panel has finite indegrees 1 or 2. The \(i\)-th payload panel, numbered \(i=1,2,\ldots\), has indegrees in \([3i,3i+2]\), so every panel is intrinsically fixed by its indegree band. The unique reversed seam fixes the chosen vertex in each endpoint cycle, so both endpoint automorphisms are trivial. Every cyclic payload panel can rotate independently, and every transitive payload panel is rigid. Thus for a fixed binary payload the full automorphism group is exactly
\[
 \prod_{\{i:\,b_i=1\}}C_3 .
\]
Two such ordinary infinite boards are isomorphic exactly when their payloads agree. The infinite board is not self-converse: exactly three vertices have infinite indegree; infinitely many have infinite outdegree. The finite reversal quotient does not assert an infinite reversing symmetry. This gives a concrete alternate structural limit for row-major Rule 30, not a prediction of center-bit behavior.

## Finite checks

All \(9!\) alignments of the two shortest nontrivial cube boards were checked. The replay also tests 5,461 word pairs with a nontrivial relabeling through eight panels and explicitly verifies the converse map.

~~~js
function T(b){
 const n=3*b.length;
 return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
  if(i===j)return 0;if(i>j)return null;
  if(i===0&&j===n-3)return 0;
  if(Math.floor(i/3)!==Math.floor(j/3))return 1;
  return b[Math.floor(i/3)]?+(j-i===1):1;
 })).map((r,i,A)=>r.map((x,j)=>x===null?1-A[j][i]:x));
}
const score=(S,T,P)=>S.reduce((z,row,i)=>z+row.reduce((s,x,j)=>s+(i<j&&T[P[i]][P[j]]!==x),0),0);
const ham=(a,b)=>a.reduce((s,x,i)=>s+(x!==b[i]),0);
function words(k){return Array.from({length:1<<(k-2)},(_,m)=>[1,...Array.from({length:k-2},(_,i)=>m>>i&1),1]);}
let trials=0,permutations=0;
const A=T([1,1,1]),B=T([1,0,1]),P=Array.from({length:9},(_,i)=>i);
function all(i){
 if(i===P.length){const d=score(A,B,P);if(d<1||d===1&&P.some((v,i)=>Math.floor(v/3)!==Math.floor(i/3)))throw Error("convexity");permutations++;return;}
 for(let j=i;j<P.length;j++){[P[i],P[j]]=[P[j],P[i]];all(i+1);[P[i],P[j]]=[P[j],P[i]];}
}
all(0);
let s=23741;
const rnd=n=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s%n};
for(let k=2;k<=8;k++)for(const a of words(k)){
 const S=T(a),n=3*k,rev=T(a.slice().reverse());
 const Q=Array.from({length:n},(_,i)=>{
   const j=Math.floor(i/3),t=i%3;
   return 3*(k-1-j)+(a[j]?[0,2,1][t]:2-t);
 });
 if(score(S,rev.map((r,i)=>r.map((v,j)=>i===j?v:1-v)),Q))throw Error("converse");
 for(const b of words(k)){
  const h=ham(a,b),R=T(b),X=Array.from({length:n},(_,i)=>i);
  if(score(S,R,X)!==h)throw Error("upper");
  for(let i=n-1;i>0;i--){let j=rnd(i+1);[X[i],X[j]]=[X[j],X[i]];}
  const d=score(S,R,X);
  if(d<h||d===h&&X.some((v,i)=>Math.floor(v/3)!==Math.floor(i/3)))throw Error("lower");
  trials++;
 }
}
if(trials!==5461||permutations!==362880)throw Error('counts');
console.log({trials,permutations});
~~~
