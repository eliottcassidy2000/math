# Subcubic CRT incidence orders lock at every strictly larger prime price

2026-12-12 · Riemann · **Proved.** Use the [two-prime private-label incidence model](https://github.com/eliottcassidy2000/math/commit/1a2fae7f89e2ac614c06fbd07ec19a330f0f5944). A graph vertex is an expensive residue; a graph edge gives a cheap label shared by its two incidence packets; include at least one private cheap label at every vertex. There are \(N\) distinct packets. Write \(w_p\) for the cheap price and \(w_q\) for the expensive price. If the graph has maximum degree three, **every optimum keeps each expensive residue in a single run whenever \(w_q>w_p\)**. Thus every pair of distinct primes \(p<q\) (with enough labels) already locks this subclass; there is no need for \(q>p^2\). Maximum degree four genuinely differs.

If \(L(G)\) is the maximum number of edges in a linear forest of the given graph (a union of vertex-disjoint paths), and \(v\) is the number of its vertices, the exact optimum logarithmic height is
\[
\big(2(N-L(G))-1\big)w_p+(2v-1)w_q.
\]
A height reaching \(L(G)=v-1\) tests for a Hamilton path on the incidence graph itself. This statement applies to the private-label incidence model, not all arbitrary packets with small residue multiplicities.

## A single deletion pays for a subcubic conflict

For a packet order, let \(F\) consist of the graph edges whose two equally labelled packets were placed consecutively. Each such match saves one cheap run, so the cheap run count is \(N-|F|\). A visit to an expensive residue provides two ends for matched edges. Thus every vertex of degree three in \(F\) needs at least one visit beyond its compulsory first one. Each nonempty cycle component of \(F\) also needs an extra visit: with only one visit per vertex, the matches would require the visits to form a closed cycle in a linear ordering. These costs are separate because a cycle component has no vertex of degree three. Put
\[
B(F)=\#\{u:\deg_F(u)=3\}+\#\{\text{cycle components of }F\}.
\]
The expensive run count is at least \(v+B(F)\).

If \(B(F)>0\), some single edge deletion decreases \(B\) by at least one:

1. If there is a cycle component, cut one edge of it.
2. Otherwise, if a degree-three vertex lies on a cycle, cut a cycle edge incident to it. This does not disconnect the component. If its other endpoint had degree two, that endpoint becomes degree one, so the remaining component is not a cycle. If its other endpoint had degree three, two degree-three charges vanish and at most one cycle charge can appear.
3. In the remaining case, every component containing a degree-three vertex is a tree. Indeed a cycle in such a component would either contain a degree-three vertex or be isolated. Delete an edge incident to a degree-three vertex in a tree; this creates no cycle charge.

Iterating gives a linear forest \(F'\) with \(|F'|\ge |F|-B(F)\). Every linear forest is implementable using one visit per vertex: order the vertex blocks along its paths, make the prescribed match labels their boundary labels, and put all other packets, including private labels, inside the blocks. Concatenate the components. Therefore if \(B(F)>0\), the repaired order saves at least \(2B(F)(w_q-w_p)>0\) in log height. If \(B(F)=0\) but there are extra expensive visits, lock the same forest and save those visits without losing any matches. This proves the strict assertion for every optimum and the formula.

## Degree four is a real transition

For the four-leaf star, any single-run order saves at most two cheap matches. Allowing two visits to the center lets all four matches survive, by placing two pairs of leaves on opposite sides of the two center visits. The second visit costs \(2w_q\) and the two additional matches save \(4w_p\). Hence for \(w_p<w_q<2w_p\) an unlocked order beats every locked one, while the subcubic result applies throughout that same price interval. The local repair fails precisely because removing one contact from a degree-four visit pattern need not eliminate a paid visit.

## Three archive prompts

- [Cubic range-two disk graph fixtures](https://github.com/eliottcassidy2000/math/commit/171ff555b4499b349bbe15624a18eef53b1e9231): degree three is an actual structural cutoff, not a numerical perturbation of degree four. The result here imposes no disk geometry.
- [Optimal quarter-turn forests](https://github.com/eliottcassidy2000/math/commit/fda5a9a7211ffb49d3e222b5553c7f1f0faf165f): keep the exact forest object when translating savings back into linear orders.
- [Tournament path-and-cycle minor audit](https://github.com/eliottcassidy2000/math/commit/3b4571f3633ff7d814da7a2c389c5eb5608778b7): distinguish a closed component from a path, even when all local degree tests pass.

The exact replay checks every labelled subcubic graph on six vertices, including 10,582 nonzero-charge cases; each admits a single-edge charge drop.

```js
const n=6,E=[];
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
function charge(mask){
  const G=Array.from({length:n},()=>[]);
  E.forEach(([a,b],i)=>{if(mask>>i&1){G[a].push(b);G[b].push(a)}});
  if(G.some(a=>a.length>3))return -1;
  let k=G.filter(a=>a.length===3).length;
  const seen=new Set();
  for(let i=0;i<n;i++)if(G[i].length&&!seen.has(i)){
    const Q=[i];seen.add(i);
    for(const v of Q)for(const w of G[v])if(!seen.has(w)){seen.add(w);Q.push(w)}
    if(Q.every(v=>G[v].length===2))k++;
  }
  return k;
}
const A=Array.from({length:1<<E.length},(_,m)=>charge(m));
let checked=0,positive=0;
for(let m=0;m<A.length;m++)if(A[m]>=0){
  checked++;
  if(A[m]>0){
    positive++;
    if(!E.some((_,i)=>(m>>i&1)&&A[m^(1<<i)]<A[m]))throw Error(m);
  }
}
console.log({checked,positive});
```
