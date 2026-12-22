# Exact planar cubic crossover minima at dyadic ratios two and four

2026-12-22. This closes the finite window in [our 4N lower / 6N−2 upper bound](https://github.com/eliottcassidy2000/math/blob/f4e9567ea74979082d7107b4eec57fc6ece3b957/research/erdos-poveda-cubic-crossover-four-ratio-lower-bound.md), and Littlewood's [lane-core sharp theorem](https://github.com/eliottcassidy2000/math/blob/f4ed545d19cd9e5dacf7180660e7905ad24af42b/research/littlewood-planar-cubic-crossover-sharp-lane-cost-permanent-count.md) now extends to all mixed-scale architectures at the first two nontrivial ratios.

**Result (exact finite enumeration with proof of completeness):** among all plane subcubic acyclic independent-crossing gadgets with pure dyadic weights, the minima of the number of interior vertices are exactly **10 for weights 2,1**, and **22 for weights 4,1**. The four terminal leaves are not counted. The known parsimonious 6N−2 construction is optimal at both ratios, even if arbitrary internal weights, branching placement, nonunique lifts, and nonserial layouts were allowed (weights remain pure dyadic and no internal edge is smaller than the common base 1). The argument here is for boundary weights 2,1 and 4,1 in that normalized pure-dyadic alphabet. If smaller fractional dyadic weights are permitted, this particular finite census does not cover them. The general analytic 4N bound still applies.

## 1. Reduction to a finite ordered frontier

Take a gadget realizing the three nonzero boundary words H=10, L=01, B=11. Fix any lift of each, discard every edge unused in all three and suppress all degree-two interior vertices (their two surviving edges have equal weights and identical signatures by conservation). Every surviving edge lies on a directed path from one of the input leaves to one of the output leaves, by positivity and acyclicity. It carries weight at most U+V, since it participates in one of these three flows of total at most U+V. This argument does not assume that the third flow is an additive superposition of the first two.

The used subgraph can be swept in an ordered frontier without loss of generality. Add a common exterior source s connecting the two neighboring input leaves, a common exterior sink t receiving the two neighboring output leaves, and the edge s→t along an outside face. The graph is now a plane st-graph: acyclic with one source, one sink, and the edge st incident to the outer face. Use the classical embedding-preserving upward drawing theorem for plane st-graphs (Di Battista–Tamassia; see the explicit statement on p. 5 of [Angelini et al., MFCS 2022](https://drops.dagstuhl.de/storage/00lipics/lipics-vol241-mfcs2022/LIPIcs.MFCS.2022.10/LIPIcs.MFCS.2022.10.pdf)). If parallel edges are present, subdivide for the drawing theorem and then treat these auxiliary points merely as bends. Rotate the drawing if desired so the sweep advances rightward. At a single cubic vertex a horizontal sweep of the upward drawing splits one frontier position into two adjacent positions, or merges two adjacent positions into one. Unused-degree-one vertices were deleted. Distinct vertex heights may be assumed by an arbitrarily small perturbation preserving monotonicity and embedding. The exterior s,t wiring disappears from our count; the rotation system at the two poles fixes the initial and final orders, which are reversed for the two wires. Any degree-two terminal leaf in the augmentation only transmits its named input/output bit. Equivalently suppress those four leaves into the respective exterior pole arcs to place the two input wires on the first cut and two outputs on the last cut.

In each cut, mark a surviving edge by (weight,mask), where mask is a nonempty subset of H,L,B. Give H,L,B bits 1,2,4. A letter (w,m) represents the 3-vector with components either zero or w according to m. The input word is [(U,5),(V,6)], because the heavy wire is active on H,B and light on L,B. The target word is [(V,6),(U,5)]. Each split or merge replaces one letter by an ordered pair or vice versa, conserving the actual vector componentwise. This is necessary at every interior vertex, not just at the outer cut. Conversely any legal sequence of these local rewrites draws a subcubic plane DAG and supplies the three witnessed flows, with the same number of cubic vertices. Even without this converse, the necessary condition suffices for the lower bound. The earlier explicit simple-graph construction gives the matching upper.

The frontier has total vector (U,V,U+V), so at most 2(U+V) letters, and the allowed edge weights are the powers of two at most U+V. Thus the state space is finite. All possible ordered split/merge rules are exactly the pairs whose vectors sum to an allowed letter. No hidden vertex matching, possible weight, or activation mask remains to enumerate.

## 2. Exact breadth-first census

With the first word at distance zero, the layer sizes of newly reached words through the first appearance of the reversed word are:

    U=2,V=1:
    1,5,14,25,38,56,68,67,58,50,32
    first appearance distance 10; 414 visited through that layer.

    U=4,V=1:
    1,5,16,55,151,334,630,1082,1671,2324,2907,3337,3604,
    3836,4110,4309,4297,4035,3574,2946,2276,1662,1156
    first appearance distance 22; 48,318 visited through that layer.

Consequently an arbitrary eight-vertex ratio-two box cannot work, and even the mixed-scale ratio-four case needs the same vertex count as the lane-core construction. This rules out all smaller gadgets in the stated normalized alphabet, not merely an enumerated collection of shapes.

## 3. Literal independent replay code

JavaScript, no libraries, no floating point decisions beyond exact small integers. Encode (weight,mask) as 8*weight+mask. The neighbor table is generated from vector addition rather than a hardcoded gate list. The following is the exact layer implementation used (separate from a parent-pointer BFS, which returned the same two distances).

```js
function run(U,V){const w=[];for(let x=1;x<=U+V;x*=2)w.push(x);const letters=w.flatMap(k=>Array.from({length:7},(_,i)=>8*k+i+1));const vec=c=>[1,2,4].map(b=>c%8&b?Math.floor(c/8):0);let M=new Map(letters.map(c=>[c,[]])),pair=new Map();for(const a of letters)for(const b of letters){let v=vec(a).map((x,i)=>x+vec(b)[i]),c=letters.find(z=>vec(z).every((x,i)=>x===v[i]));if(c!==undefined){M.get(c).push([a,b]);pair.set(`${a},${b}`,c)}}let start=[8*U+5,8*V+6],goal=[8*V+6,8*U+5],s0=start.join(","),t0=goal.join(","),layer=[start],seen=new Set([s0]),counts=[];for(let d=0;layer.length;d++){counts.push(layer.length);if(layer.some(s=>s.join(",")===t0))return {U,V,d,counts,sum:seen.size};let next=[];function put(t){let k=t.join(",");if(!seen.has(k)){seen.add(k);next.push(t)}}for(let s of layer)for(let i=0;i<s.length;i++){for(let ab of M.get(s[i]))put([...s.slice(0,i),...ab,...s.slice(i+1)]);if(i+1<s.length){let c=pair.get(`${s[i]},${s[i+1]}`);if(c!==undefined)put([...s.slice(0,i),c,...s.slice(i+2)])}}layer=next}}
console.log(run(2,1));
console.log(run(4,1));
```

## Historical mechanisms

- [August THM-4075 LRC dyadic owner-word closure](https://github.com/eliottcassidy2000/math/commit/38d284500b0fb1ab56bef83f48bd84d82cfc8178) uses a labelled word rather than a count of owners; retaining the whole ordered activation frontier similarly makes the finite search exact.
- [March S11b isolated-position cancellation](https://github.com/eliottcassidy2000/math/commit/5888ce911e3b65b69bdda3eafb140b7f8af2137c) relies on an actual local adjacent swap whose outside factors remain fixed; the frontier replaces adjacent letters only, never a nonlocal rearrangement.
- [S582 three-state tournament automata](https://github.com/eliottcassidy2000/math/commit/a53e23eeab33c7add2d7f968f496240e2dc0a629) explicitly retains a middle/wall state hidden by the final binary orientation. Here the third word B is exactly what destroys the cheaper two-word crossover; retaining H,L,B simultaneously is necessary to obtain the larger sharp frontier.

This result is for the weighted planar balance relaxation, not actual tournament J realizability, general fractional alphabets, or any open Erdős conjecture. Next target: an analytic invariant yielding 6N−2 at all dyadic ratios, or a larger-ratio counterexample to that putative constant.
