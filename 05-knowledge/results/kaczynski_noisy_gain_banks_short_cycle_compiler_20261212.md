# A polynomial gain upgrade from 35 comparison vertices

Extend [Shannon's gain-code upgrade](https://github.com/eliottcassidy2000/math/blob/848f86302d8f019ec106b634ab919612edf52c8d/05-knowledge/results/shannon_p_state_quartet_gain_code_distance_20261212.md) without a signature search. Let G be any simple graph on N≥35 vertices with M≥ceil(dN/2) edges, for 3≤d≤N−1. There are d pairwise edge-disjoint cycles, constructible by repeated shortest-cycle search. If G is also d-edge-connected, a gain code of distance d follows over any field with a nontrivial unit, using the *same edges*: set all gains to one except for one selected edge in each cycle, which receives that unit in either chosen direction. Since the cycles are edge-disjoint each has nontrivial product. A full-support change violates at least one edge in each, and a proper support already pays the cut of size d. This proves distance at least d (exact when the minimum-degree bound is tight). It is a result about the p-state linear read, not an implementation by the existing literal signed Pfaffians.

For a line-graph quartet graph, N=binom(n,2), so n≥9 suffices whenever the needed ordinary cut bank is available. Unlike enumeration of sparse cycle signatures, this is polynomial even when d grows with N.

## Proof of cycle extraction

Use the [irregular Moore bound of Alon–Hoory–Linial](https://www.math.tau.ac.il/~nogaa/PDFS/ahl1.pdf): an N-vertex graph of average degree D≥2 and girth g satisfies the ordinary Moore inequalities with D substituted for the degree. For N≥64, any graph of average degree at least 5/2 has a cycle of length at most L=2 floor(N/8)≤N/4. Otherwise the odd-girth Moore inequality with radius floor(N/8) gives N≥1+5((3/2)^floor(N/8)−1), which is false for N≥64 (check each block endpoint 8u+7, and the exponential factor grows by 3/2 when u increases).

Remove shortest cycles for the first d−1 steps. Before each such step the average degree is at least d−2(d−2)L/N≥5/2, using d≥3. After these steps the average is still at least d−2(d−1)L/N≥2, so the last cycle exists. For 35≤N<64 the same method with the exact current average and both even and odd Moore formulas verifies all d. The finite audit uses integer arithmetic. This is a sufficient constructive bound, not an impossibility assertion for smaller N.

```js

function gmax(N,E){
 if(E<N)return 0;
 const n=BigInt(N),d=BigInt(2*E),b=d-n;
 for(let L=4;L<=N;L++){
  const r=L>>1, odd=L%2, p=r-1;
  let sum=0n;for(let i=0;i<r;i++)sum+=b**BigInt(i)*n**BigInt(p-i);
  const lhs=odd?n**BigInt(r)+d*sum:2n*sum;
  if(lhs>n**BigInt(r+odd))return L-1;
 }
 return N;
}
function cert(N,d){
 let E=Math.ceil(N*d/2);
 for(let i=0;i<d-1;i++){const g=gmax(N,E);if(!g)return false;E-=g;}
 return E>=N;
}
const bad=[];
for(let N=4;N<64;N++)for(let d=3;d<N;d++)if(!cert(N,d))bad.push([N,d]);
if(bad.some(([N])=>N>=35)||bad.at(-1).join()!=='34,3')throw Error('threshold');
console.log(bad);

```
