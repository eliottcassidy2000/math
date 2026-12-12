# One quartic trace reads the switching class of a prime-tagged tournament

Input: the December [Schanuel release](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md#december-12-2026), [Weil's linear-versus-polynomial dictionary](https://github.com/eliottcassidy2000/math/commit/61910b6f746f9340f07495ee7c5e9a3039ba173d), and [Shannon's mixed Pfaffian criterion](https://github.com/eliottcassidy2000/math/commit/ed5ae779827a87785c3b5317b7bf6fa275898b76). The log-weighted assertion below uses only algebraic independence of distinct prime logs, conditional on the reported Schanuel input. The square-root version and the finite reconstruction are unconditional. This is exact equality, not robust recovery from rounded spectral data.

## The result

Fix a labeled simple graph G and assign a different prime p_e to each unoriented edge. Encode an orientation by a real skew matrix A: A_ij=+w_e for a forward edge i→j, A_ji=−w_e, and zero off the support. Use either w_e=√p_e unconditionally or w_e=log p_e under the stated input.

For every k≥2, tr(A^(2k)) by itself detects the signed products around *all simple cycles of length 2k*. Consequently two orientations have identical skew spectra exactly when they agree on the signed products around every simple even cycle. In fact, on the complete graph K_n for n≥3, **one quartic trace** suffices for the whole spectrum equality relation: it recovers the orientation up to vertex switching and global reversal, and it cannot do better.

There are exactly 2^(binom(n,2)−n) quartic trace values on labeled orientations of K_n. A bank of binom(n,2)−n individual four-cycle sign tests attains that classification and is optimal. To recover the full labeled orientation from that trace with additional edge-direction observations, exactly n edges are necessary and sufficient. An observation graph works exactly when it is connected and nonbipartite. A star plus one leaf-to-leaf edge is minimal.

## Separating support before demanding transcendence

Expand the trace into closed walks. For a simple even cycle C of length l there are 2l walks with that same edge support, namely l starting vertices and both directions. Reversal multiplies the signed product by (−1)^l=+1, so its coefficient is ±2l. In the log model the squarefree monomial ∏_(e in C) log p_e is independent of all other multiplicity monomials by the Schanuel input.

But when w_e=√p_e, separate the sum by the **set of edges used an odd number of times**. Products of distinct square roots of the tagged primes are a rational basis of their multiquadratic extension: the rational prime square classes are independent by valuations, and the resulting independent Galois sign flips give orthogonal characters. In degree l the sector belonging to the l edges of C has no room for any additional traversal or any repeated edge. Thus the same ±2l coefficient is visible without independence of arbitrary monomials. An exact algebraic read can project to that sector by the character-weighted average over the independent sign flips. In degree four every other walk has only even multiplicities, so the entire quartic trace is an orientation-independent rational term plus the signed squarefree four-cycle sectors.

For the converse, expand the characteristic polynomial by principal minors and use det(A_S)=Pf(A_S)^2 when |S| is even (odd skew minors vanish). Each product in the square comes from two perfect matchings on the same support. Doubled edges contribute an orientation-independent square, while their symmetric difference is a disjoint union of alternating simple even cycles. The relative sign between two orientations therefore depends only on the corresponding cycle products. This proves equality of all principal minors and the characteristic polynomial once all even cycle products agree. Conversely a matching spectrum gives every trace power and hence those products. A general graph need not reduce to switching and global reversal: two triangles sharing a single vertex have no simple even cycle. Reversing just one triangle is invisible to the spectrum, but is not obtainable by switching or by switching followed by reversal.

## Reconstructing and marking the tournament

Compare orientations by their edgewise sign ratios r_ij∈{±1}, independent of the direction used to traverse an edge. Switching by vertex signs lets us set every r_0i to +1 at an anchor 0. The four-cycle 0–i–j–k–0 now reads r_ij r_jk on the two adjacent edges of the remaining complete graph. Its line graph is connected, so all these products determine all leaf-edge ratios up to one common sign. A common negative leaf-edge sign is precisely what remains of global reversal after switching the anchor's star. This also gives a sparse readout: on any spanning tree of the leaf-edge line graph, read one four-cycle per tree edge. The number is binom(n−1,2)−1=binom(n,2)−n. It is optimal because the leaf-edge signs modulo common negation have exactly that many free binary coordinates. At n=3 the bank is empty and there is one class.

An invisible transformation has r_ij=λ d_i d_j, global λ∈{±1} and vertex switches d_i∈{±1}, with simultaneous negation of all d irrelevant. Distinct choices give 2^n different transformations because the complete graph has a triangle. An observation graph H kills the ambiguity exactly when the only such transformation with λ d_i d_j=1 on all its edges is the identity. If H is disconnected there is a nontrivial component switch; if it is bipartite, alternating d in its components gives a nontrivial λ=−1 transformation. When H is connected and nonbipartite, an odd circuit forces λ=+1 and connectedness forces all d_i equal. Hence exactly n additional binary directions are necessary and suffice, via any connected spanning unicyclic graph with odd cycle.

## Exact replay

The replay enumerates 33,864 orientations at orders 3 through 6, checks 300,160 sparse cycle readings and 33,864 gauge-breaking mark records, and separately checks closed-walk multiplicities in the squarefree sectors of the four-point trace. The sector and spectrum proofs above hold in all orders; this is a finite regression check only.

```js
const assert=(x,s)=>{if(!x)throw Error(s)};
let tournaments=0,fourCycles=0,markerTests=0,walkControls=0;
const edges=n=>{const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);return e};
const pair=(i,j)=>Math.min(i,j)+":"+Math.max(i,j);
for(let n=3;n<=6;n++){
 const E=edges(n), m=E.length, ix=new Map(E.map(([i,j],k)=>[pair(i,j),k]));
 const e=(i,j)=>ix.get(pair(i,j));
 const V=E.filter(([i])=>i>0), adj=(a,b)=>a.some(x=>b.includes(x));
 const list=[[0,-1]], seen=new Set([0]), C=[];
 for(const [i] of list)for(let j=0;j<V.length;j++)if(!seen.has(j)&&adj(V[i],V[j])){
  const b=V[i].find(x=>V[j].includes(x)),a=V[i].find(x=>x!==b),c=V[j].find(x=>x!==b);
  C.push([e(0,a),e(a,b),e(b,c),e(c,0)]);seen.add(j);list.push([j,i]);
 }
 assert(C.length===m-n,"minimal quartet count");
 const f=new Map(), inv=new Map(), marked=new Set();
 for(let mask=0;mask<1<<m;mask++){
  const d=k=>mask>>k&1, z=V.map(([i,j])=>d(e(i,j))^d(e(0,i))^d(e(0,j)));
  const g=z.map(a=>a^z[0]).join("");
  const h=C.map(c=>c.reduce((s,k)=>s^d(k),0)).join("");
  assert(!f.has(h)||f.get(h)===g,"four-cycles recover normalized switching class");
  assert(!inv.has(g)||inv.get(g)===h,"quartet test is gauge invariant");
  f.set(h,g);inv.set(g,h);fourCycles+=C.length;
  const mark=[...E.filter(([i])=>i===0),V[0]].map(([i,j])=>d(e(i,j))).join("");
  assert(!marked.has(h+"/"+mark),"star plus chord separates");marked.add(h+"/"+mark);markerTests++;tournaments++;
 }
 assert(f.size===2**(m-n),"class size");
}
const n=4, E=edges(n), get=(i,j)=>E.findIndex(([a,b])=>pair(a,b)===pair(i,j));
for(let mask=0;mask<64;mask++){
 const W=(i,j)=>(i<j?1:-1)*((mask>>get(i,j)&1)?-1:1);
 const classes=new Map();
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++)for(let d=0;d<n;d++){
  const P=[a,b,c,d,a],es=P.slice(0,4).map((v,i)=>get(v,P[i+1]));if(es.includes(-1))continue;
  const k=es.reduce((s,e)=>s^(1<<e),0);
  const sign=P.slice(0,4).reduce((s,v,i)=>s*W(v,P[i+1]),1);
  classes.set(k,(classes.get(k)||0)+sign);walkControls++;
 }
 for(const [k,v] of classes)if(k)assert(Math.abs(v)===8,"a squarefree four-cycle coefficient");
}
console.log({tournaments,fourCycles,markerTests,walkControls});
```
