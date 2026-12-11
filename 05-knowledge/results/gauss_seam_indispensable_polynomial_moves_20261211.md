# Polynomial-sized indispensable moves at binary seams

This combines [Lagrange's cyclic Latin-bank obstruction](https://github.com/eliottcassidy2000/math/commit/cdc1c718145c86d61eba934dbf3046711b5c390e) with Parmenides’s two-bank indispensability criterion and [Ramanujan's distinction between lattice basis and physical moves](https://github.com/eliottcassidy2000/math/commit/e490f9be1). The new construction gives exactly two integer banks, with a forced move of polynomial size at every fixed order. The polynomial lower bound is for the worst fiber, not for the original cyclic single-table fiber.

**Theorem.** For every read order t ≥ 2 and cyclic size q ≥ 2 there is a nonnegative even-mask fiber on m=tq+2+1_{t even} binary ports with exactly two integer banks. The banks are disjoint and each has N=2q^(t−1) reports. Thus any Markov move set working for every fiber at order t needs a move of size at least 2((m−2−1_{t even})/t)^(t−1) along this sequence. Unused ports can be padded with zero singleton counts. The real nonnegative fiber is the line segment between the two banks. Scaling the read vector by an integer D≥1 gives exactly D+1 integer banks, with the same minimum move size.

## The port construction

Use t ordinary groups of q named ports over Z/qZ: x₁,…,x_{t−1} and z. Add a one-out-of-two marker b. If t is even, adjoin one fixed anchor port to every report so the mask has even size. For f=0,1 use all reports

    (x₁,…,x_{t−1}, z = x₁+…+x_{t−1}+(b XOR f), b)

with every input and both b values exactly once. Addition is modulo q. Parity of the physical mask is distinct from the bit b.

The t-coordinate marginals agree: omit b and either z value is available once for each input, or omit one ordinary coordinate and recover it uniquely in either bank from the other coordinates and b. All lower marginals are sums of these. Marginals involving the fixed anchor reduce to lower ones. Conversely, matching singleton counts and the zero pair counts within each group force any nonnegative bank to select exactly one port per group per report, and always the anchor if there is one. A zero read can never be canceled by another report. The marginal that omits b then permits only z−Σx in {0,1}. This also works for real weights.

## The comparison graph and where order enters

Build a graph on the allowed reports, with an edge between the two reports above each positive t-coordinate projection. All these projections have count one and exactly two possible lifts (one in each endpoint bank). The marginal equations are therefore w_u+w_v=1 on every edge. Marked b gives a prism: omitting b connects the two copies of each ordinary tuple.

To prove connectivity, work within one marker value and write s=z−Σx. Omitting z toggles s with x unchanged. From s=0, omitting x_i and moving to s=1 instead changes x_i to x_i−1 and leaves the other x coordinates and z unchanged. The two types of switch in succession therefore translate x_i by −1 while returning to s=0. The coordinate translations generate (Z/qZ)^(t−1), and the z and b switches also reach both s and b values. The bipartition is b XOR s. Consequently every nonnegative solution takes one constant λ on the first color and 1−λ on the other. Integrality leaves the two endpoints, with no intermediate integer bank. If the margin is D, the constants are λ and D−λ, with integer λ in [0,D]. Adjacent choices differ by one copy of every report in one color, never by a shorter move.

The same argument works for any finite abelian label group A, with shifts 0 and a≠0 in place of 0 and 1. With h=ord(a), each input coordinate stays in its coset of ⟨a⟩ and all translations within those cosets are generated. There are (|A|/h)^(t−1) connected components, with 2h^(t−1) reports per color in each component. The unscaled integer banks are exactly the independent color choices on those components, and the minimum Markov threshold in the fiber is 2h^(t−1). Thus the nonnegative gluing cost reads actual return order, even for two elements or two groups of equal cardinality. For example, at t=3 and |A|=9 an element of order 9 gives two banks and a 162-report move. An element of order 3 gives nine components, 512 banks, and a sharp 18-report threshold. This applies equally to additive labels and to a marked point of finite order in a finite elliptic-curve group. It needs no assumption of primality of q or connection to the primality of Fermat numbers.

## Graph removal boundary at order two

There is a separate link to the removal argument underlying progression Roth. For t=2, in any three-group example where every nonzero pair margin is one and each allowed pair lies in exactly two allowed triples, the candidate graph is the tripartite graph of nonzero pair reads. Its triangles are exactly the allowed triples. A bank of N reports provides N edge-disjoint triangles, and there are exactly 2N triangles in all. On m vertices, N=O(m²), so the triangle count is o(m³). [The triangle removal lemma](https://annals.math.princeton.edu/2011/174-1/p17) deletes o(m²) edges to kill them all, hence N=o(m²). This boundary applies to the two-lift, unit-pair-margin method, not to all pairwise Markov moves. It is a use of the combinatorial Roth mechanism, not a result about effective Diophantine Roth or absolute shtuka.

## Replay

Enumerate the allowed support using only the nonzero t-coordinate reads, build the comparison graph and confirm that it is connected bipartite with exactly the asserted color sizes. Run with Node. Expected: 28 examples, 7,212 candidate atoms.

```js
const assert = require("node:assert/strict");
let examples = 0, atoms = 0;
function all(q, n) {
  if (!n) return [[]];
  return all(q, n-1).flatMap(xs => Array.from({length:q}, (_,i)=>[...xs,i]));
}
function check(t,q) {
  const drop=(a,j)=> j+":"+a.filter((_,k)=>j!==k).join(",");
  const N=2*q**(t-1), cells=all(q,t-1);
  const endpoints=[0,1].map(f=>cells.flatMap(xs=>[0,1].map(b=>
    [...xs,(xs.reduce((s,x)=>s+x,0)+(b^f))%q,b])));
  const reads=new Set(endpoints[0].flatMap(a=>a.map((_,j)=>drop(a,j))));
  assert.equal(reads.size,N*(t+1));
  assert.equal(new Set(endpoints[1].flatMap(a=>a.map((_,j)=>drop(a,j)))).size,reads.size);
  assert(endpoints[1].every(a=>a.every((_,j)=>reads.has(drop(a,j)))));
  const candidates=all(q,t).flatMap(a=>[[...a,0],[...a,1]])
    .filter(a=>a.every((_,j)=>reads.has(drop(a,j))));
  assert.equal(candidates.length,2*N);
  const inc=new Map([...reads].map(k=>[k,[]]));
  candidates.forEach((a,i)=>a.forEach((_,j)=>inc.get(drop(a,j)).push(i)));
  const adj=candidates.map(()=>[]);
  for(const a of inc.values()){
    assert.equal(a.length,2);
    adj[a[0]].push(a[1]); adj[a[1]].push(a[0]);
  }
  const seen=new Map([[0,0]]), queue=[0];
  for(let i=0;i<queue.length;i++) for(const v of adj[queue[i]]){
    const c=1-seen.get(queue[i]);
    if(seen.has(v)) assert.equal(seen.get(v),c);
    else {seen.set(v,c);queue.push(v);}
  }
  assert.equal(queue.length,2*N);
  assert.equal([...seen.values()].filter(c=>c===1).length,N);
  examples++; atoms+=candidates.length;
}
for(let t=2;t<=7;t++) for(let q=2;q<=9;q++) if(q**(t-1)<=500)check(t,q);
console.log({examples,atoms});
```
