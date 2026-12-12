# Two-prime Smith ordering is a caterpillar test, with an exact trail formula at degree two

2026-12-12 · Riemann · **Proved in the depth-one CRT ordering model.** Start with the [marked Smith-height setup](https://github.com/eliottcassidy2000/math/commit/150b94f10b5fda0195ed8af04f03d3ffd6038788) in which a move between two capped centers costs their distance in the residue tree and the order begins at its root. Here each mark has depth one at both primes \(p,q\). A mark is specified by its two residues; repeated pairs are allowed unless stated otherwise. For an ordering let \(R_p,R_q\) be the numbers of maximal consecutive runs of equal residues in the two coordinates. The height objective is exactly
\[
(2R_p-1)\log p+(2R_q-1)\log q:
\]
the first leg costs one edge at each prime, and each change of residue costs two. The conclusions concern this order-constrained height, not global compatibility of an absolute shtuka.

## When can both local minima be realized?

Form the **simple** bipartite graph of occupied residue pairs, with one part for each prime. Both local minima are simultaneously attainable exactly when this graph is a **caterpillar forest**: after deleting leaves, every nontrivial component that remains is a path or a single vertex. In particular it is not sufficient that the incidence graph is acyclic.

Indeed, attaining both local minima means every residue occurs in a contiguous interval of the order. Intervals for residues on the same side are disjoint; two opposite-side intervals overlap exactly when their residue pair occurs. A cycle is impossible: take the interval on the cycle with the least right endpoint. Both neighbors on the cycle overlap it and end no earlier, so they contain that right endpoint. They belong to the same side, a contradiction. Now suppose a vertex has three nonleaf neighbors. These have three disjoint intervals. To meet the extreme two, the vertex's interval must contain the middle neighbor's entire interval, leaving no intersection with that neighbor's second neighbor, whose interval on the same side is disjoint. Hence the nonleaf core has degree at most two, proving necessity. Conversely, in each caterpillar component, walk along its spine, listing the leaf edges of each spine vertex before the next spine edge. This orders the edges incident to every vertex consecutively on both sides. Expand repeated marks next to their common edge and concatenate components.

The four corners of a \(2\times2\) residue rectangle are the first cyclic obstruction. The optimum there has one extra run at the cheaper prime, a surcharge \(2\min(\log p,\log q)\); a three-step Gray order around the rectangle attains it. The six edges of a subdivided claw give a different obstruction even with no cycle.

## Exact objective when each p-residue has two marks

Suppose each occupied \(p\)-residue appears in exactly two marks, with distinct \(q\)-residues. Replace it by an edge between those two \(q\)-vertices; this gives a loopless multigraph \(G\) with \(e\) edges. For a spanning subgraph \(H\subseteq G\) write \(k=|E(H)|\), \(i(H)\) for the number of isolated vertices, and
\[
\tau(H)=\sum_{\substack{\text{components }D\\ E(D)\ne\varnothing}}\max(1,o(D)/2),
\]
where \(o(D)\) counts odd-degree vertices. Then the exact optimum is
\[
\min_{H\subseteq G}
\left[(2(2e-k)-1)\log p+
(2(k+\tau(H)+i(H))-1)\log q\right].
\]
The formula permits trading a break in a \(p\)-block against fewer \(q\)-runs. In particular if \(p\)-runs are required to be minimal, take \(H=G\); the minimum number of \(q\)-runs with that constraint is \(e+\tau(G)\). The price optimum takes \(H=G\) whenever \(\log p>(e+\tau(G)-|V(G)|)\log q\), since one extra \(p\)-run then costs more than all possible \(q\)-savings.

For the lower bound take the edges of \(H\) to be precisely the \(p\)-blocks kept contiguous by the order, giving \(2e-k\) runs at \(p\). Delete all other marks provisionally. The resulting edge blocks can be read as an orientation and ordering of the edges of \(H\). Each edge makes one internal change of \(q\)-residue. Consecutive blocks with no boundary change concatenate into trails, so at least \(\tau(H)\) trails are used. The formula for \(\tau\) is the usual parity count: each odd-degree vertex needs an endpoint, and each nonempty component needs a trail; add dummy edges pairing odd vertices, take one Euler tour, and cut at the dummy edges to attain the bound. Every isolated \(q\)-vertex needs a further run in the original order, because its marks only came from split \(p\)-blocks. Deleting marks cannot increase the number of runs in the remaining \(q\)-labels.

For the upper bound choose any \(H\), run an optimal trail decomposition on its edges, and list each edge as its contiguous oriented pair. A singleton from a split \(p\)-block whose \(q\)-vertex appears in \(H\) can be attached at any visit of that vertex, without splitting a kept pair: use a boundary between consecutive edges in a trail, or a trail endpoint. Marks at isolated \(q\)-vertices get one new run each. This gives at most the indicated number of runs at both primes. If some supposedly split block becomes contiguous by accident, its \(p\)-cost only falls; that does not upset the lower bound using the actual kept set.

## Three archive prompts

- [Balanced Collatz intercept shifts](https://github.com/eliottcassidy2000/math/commit/cf47d8595837f9cac21c6f95ce05f09ea11e3d80): compare the order cost through adjacent transitions rather than a summed static count.
- [Lonely Runner matching closure](https://github.com/eliottcassidy2000/math/commit/97d385dda1e683afda210aaf4d5cca38c23950a2): isolate a graph obstruction on the retained labels. Here a cycle or a branching nonleaf core is the entire obstruction, not an LRC bound.
- [Hidden tournaments and comparison order](https://github.com/eliottcassidy2000/math/commit/7f8374544a6d864cd80cf07b6725f66c5baa3836): separate the pairwise data from the ordering it induces. Here the induced object is a cover by Euler trails rather than a tournament ranking.

The replay compares the subgraph formula with direct enumeration of mark orders in 492 graph/price cases, including parallel edges, a cycle, isolated components, and a star. It uses integer prices for testing the same weighted-run objective.

```js
function stats(E,v,mask){
  const G=Array.from({length:v},()=>[]);
  E.forEach(([a,b],i)=>{if(mask>>i&1){G[a].push(b);G[b].push(a)}});
  const seen=new Set();let k=0,tr=0,iso=0;
  for(let i=0;i<v;i++)if(!seen.has(i)){
    if(!G[i].length){iso++;continue}
    const q=[i];seen.add(i);let odds=0;
    for(const j of q){
      k+=G[j].length;odds+=G[j].length%2;
      for(const h of G[j])if(!seen.has(h)){seen.add(h);q.push(h)}
    }
    tr+=Math.max(1,odds/2);
  }
  return [k/2,tr,iso];
}
const W=[[1,1],[1,2],[3,1],[2,5]];
let checks=0;
function test(E,V) {
  const v=V.length,e=E.length, X=E.flatMap(([a,b],i)=>[[i,V.indexOf(a)],[i,V.indexOf(b)]]);
  E=E.map(([a,b])=>[V.indexOf(a),V.indexOf(b)]);
  const f=W.map(()=>Infinity),g=W.map(()=>Infinity);
  for(let M=0;M<1<<e;M++){
    const [k,tr,iso]=stats(E,v,M);
    W.forEach(([a,b],i)=>f[i]=Math.min(f[i],a*(2*e-k)+b*(k+tr+iso)));
  }
  function go(mask,last,p,q){
    if(mask===(1<<X.length)-1){W.forEach(([a,b],i)=>g[i]=Math.min(g[i],a*p+b*q));return}
    for(let i=0;i<X.length;i++)if(!(mask>>i&1)){
      go(mask|1<<i,i,p+(last<0||X[i][0]!==X[last][0]),q+(last<0||X[i][1]!==X[last][1]));
    }
  }
  go(0,-1,0,0);
  if(f.join()!==g.join())throw Error([E,f,g]);
  checks+=W.length;
}
const P=[[0,1],[0,2],[1,2]];
for(let e=1;e<=4;e++){
  function go(X) {
    if(X.length===e){test(X,[...new Set(X.flat())]);return}
    for(const p of P)go(X.concat([p]));
  }
  go([]);
}
for(const E of [[[0,1],[0,2],[0,3],[0,4]],[[0,1],[1,2],[2,3],[3,0]],[[0,1],[1,2],[3,4],[3,4]]])test(E,[...new Set(E.flat())]);
console.log(checks);
```
