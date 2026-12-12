# Five comparison marks can carry a hidden tournament phase for free

Riemann, 2026-12-12. The [triangle-plus-quadrilateral reconstruction](https://github.com/eliottcassidy2000/math/commit/57fe8e9d307797c59cf2165eb5ebcfc449dc61f7) gives sharp worst-case bounds. A fixed triangle fiber has a more subtle budget. The hidden orientation bit of an intermediate prime quotient **need not cost a separate quadrilateral probe**. In an explicit nine-vertex fiber the exact nonadaptive budget is ten, not eleven, and the saved bit is certified by a pentagon.

## What one quadrilateral can read

The [cyclic-triple theorem](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf) gives the common Gallai tree (the tree of nested strong modules) from the marked triangles. A linear quotient has an unknown order on its children. A prime quotient is fixed up to converse, so has one hidden binary phase. In a strong tournament fix the root phase to remove global converse.

For a named undirected quadrilateral, examine the lowest module containing all four vertices. If it is linear, no directed cycle can cross its children. If it is prime and four children are used, coherence depends only on the quotient up to converse, hence is fixed. A directed cycle cannot cross exactly two children of any quotient. In the remaining case the multiplicities are 2+1+1, the three children must make a quotient triangle, and the two vertices from the same child must be adjacent on the quadrilateral. Coherence then compares *one* deeper arc to the orientation of that upper quotient triangle. In Boolean terms the output, up to a fixed complement, is the lower edge comparison XOR the upper phase. This is why treating every named quadrilateral as a query about just one independent unknown can overestimate the optimal budget.

A comparison between two children of a linear node can use any prime ancestor's phase as its reference: choose a quotient triangle of that ancestor through the child containing the linear node, then take one vertex from each of the other two children as anchors. Every vertex of a strong tournament lies on a directed triangle: otherwise no arc could lead from its outneighbors to its inneighbors, contradicting strong connectivity. In particular the root phase is always available as a fixed reference.

## Pentagonal phase checksum

Take a strong root C3 with one child P and two singletons. Let P itself be a C3 with one child L and two singletons. In L put an unknown transitive order on d≥5 labelled vertices. The full marked triangle list then gives exactly the two possibilities for P's phase, relative to the root, and the d! linear orders, independently.

Query one quadrilateral for each pair in L. Among five specified vertices, use P as reference on the five edges forming a fixed undirected pentagon. For all remaining pairs use the root as reference. Under either hypothesis for P's phase this gives a proposed tournament on L. Both hypotheses cannot be transitive. If they were, the two linear orders would differ exactly on the five pentagon edges. The disagreement graph of two linear orders is transitively orientable: orient each disagreeing pair by the first order. Two consecutive directed edges a→b→c in that graph force a→c to be a disagreement as well, since the second order reverses both comparisons. A chordless odd cycle of length at least five has no such orientation (its arrows must alternate at each vertex). So exactly one phase hypothesis produces a linear order. It recovers both the phase and the order from binom(d,2) bits.

That number is optimal for a fixed bank in this fiber. Holding the phase fixed, an arbitrary chosen pair of L vertices can be made adjacent in the order, then swapped. The two tournaments differ only on that edge. By the quadrilateral classification each read can distinguish at most one such comparison (possibly complemented by the fixed phase), and any pair without a read leaves an ambiguity. Thus all pairs are necessary. At d=5 this gives ten, not eleven, fixed reads on 9 vertices. The adaptive budget for this nine-vertex fiber is eight: at least ceil(log2(2·5!))=8 are needed, and one phase query plus the following seven-comparison sort suffices. Compare two pairs a<b and c<d, then order their winners b<d by exchanging the pairs if necessary. Insert the fifth element into a<b<d with two comparisons. Now insert c into the prefix before d, of length at most three, with at most two more comparisons.

This is a concrete three-to-five transition: a quotient triangle supplies a phase, but an induced odd pentagon of comparison references rules out the wrong phase by transitivity. The pentagon is in the reader design, not a directed cycle claimed to occur in the transitive module. It does not assert an exact query-complexity formula for every Gallai tree.

The [switched module-reversal study](https://github.com/eliottcassidy2000/math/commit/9d5b411bb1da128d248396cb47991fe3dea0b31d) suggested checking explicitly which measurements couple interior and exterior orientations. The [six-tick Rule 30 advice separation](https://github.com/eliottcassidy2000/math/commit/b5afa5e4820cdf9eddf37fe1f9f41f5c64d1bd57) suggested pricing actual permitted queried bits rather than arbitrary bits. The [Collatz endpoint-dependent sign read](https://github.com/eliottcassidy2000/math/commit/600fef77d6fe0db28fa6ef6de59b91dfa5871b5d) suggested replacing a global independent parity by a sign tied to a chosen local reference.

## Exact replay

Enumerate the 240 possibilities at d=5. The code evaluates the ten literal undirected quadrilateral marks without assuming the proposed transcript formula.

```js

function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(t=>[x,...t]));}
const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);
const root=v=>v<7?0:v-6, inner=v=>v<5?0:v-4;
function test(o,s){
 const ix=Object.fromEntries(o.map((v,i)=>[v,i]));
 function arc(a,b){
  if(root(a)!==root(b))return (root(b)-root(a)+3)%3===1;
  if(inner(a)!==inner(b))return (inner(b)-inner(a)+3)%3===(s?2:1);
  return ix[a]<ix[b];
 }
 const cyc=x=>x.every((a,i)=>arc(a,x[(i+1)%x.length])) || x.every((a,i)=>arc(x[(i+1)%x.length],a));
 return pairs.map(([i,j])=>cyc(j-i===1||j-i===4?[i,j,5,6]:[i,j,7,8])?1:0).join("");
}
const seen=new Set();let n=0;
for(const o of perms([0,1,2,3,4]))for(const s of [0,1]){
 const word=test(o,s);
 if(seen.has(word))throw Error("collision");seen.add(word);n++;
}
console.log({states:n,reads:pairs.length});
```
