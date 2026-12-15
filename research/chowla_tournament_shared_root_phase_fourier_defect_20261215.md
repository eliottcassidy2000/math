# One shared tournament root imposes an extra Fourier rank

## What the Chowla source keeps
The [public Chowla repository at eb022d3](https://github.com/Vlado-V/ordinary-chowla/tree/eb022d3b81880c295389e55757edebb56e03eb8d) states ordinary fixed-shift Liouville correlations conditional on primitive Dirichlet GRH, with an unconditional local criterion. The read in [Direct/Fiber.lean](https://github.com/Vlado-V/ordinary-chowla/blob/eb022d3b81880c295389e55757edebb56e03eb8d/Chowla/Direct/Fiber.lean#L43-L63) is an actual product projection onto the witness bundle; its kernel injects into the other, original source factor. [Direct/Comparison.lean](https://github.com/Vlado-V/ordinary-chowla/blob/eb022d3b81880c295389e55757edebb56e03eb8d/Chowla/Direct/Comparison.lean) separately calls the local comparison on that projection. The source does not assert that a contracted product can recover all the factor symmetries. The following finite tournament observer distinguishes those tasks.

## Fourier rank of a common root phase
Let V=F₂^d. A tournament has a named root and disjoint banks of vertices indexed by V. For bank i denote each root edge by its sign g_i(x) in {±1}. The other tournament edges may be arbitrary: these claims concern the marked root-edge observer, not automorphisms of its unobserved complement. Translate every bank by the same a. A separately switchable root in each bank allows g_i(x+a)=ε_i g_i(x) with an independent sign ε_i. A physical shared root requires **one** ε working for all i,x.

Let S_i be the Walsh support of g_i and put W=span of the differences within each S_i, summed over i. For one bank, translation multiplies mode ξ by (−1)^(ξ·a). It scales the whole bank by one sign iff ξ·a is constant on S_i. Thus independently admissible directions form W^⊥. In that group the individual signs read (−1)^(λ_i·a), where λ_i may be any element of S_i; its class modulo W is well-defined. The shared-root group is the annihilator of the span of **all** differences in the union of the supports. In particular if
```
r = dim span{ λ_i + λ_1 mod W : i>1 },
```
the shared-root group has index 2^r in the independent-root group. Exactly r independent pair phase checks are necessary and sufficient on that group. If one is restricted to checking pairs on any fixed connected graph of banks, its edges still span every required difference by telescoping along paths, so a choice of r suffices.

The upper bound min(d,m−1) for r is sharp: take constant g_1 and m−1 independent linear Walsh characters in the other banks whenever d≥m−1, with extra repeated banks if needed. Their individual Fourier supports are singletons, so no single-bank test of constancy can discover the missing common phase.

## The same-address contraction needs an anchor
Even keeping every same-address pair product g_i(x)g_j(x) forgets simultaneous multiplication by *any* sign function h(x), not only a single global root switch. Pair products on a spanning tree of banks reconstruct all relative bank signs at each x. A translation preserving these products has the same derivative g_i(x+a)/g_i(x) for all i at each x; one marked bank is then enough to test whether that derivative is constant in x. No additional entire bank is needed. Without the anchor there is real ambiguity: take every g_i equal to the same nonlinear spike sign on V with d≥2. All pair products are constant, but no nonzero translation has constant derivative. Compare to setting every g_i=1: the very same pair data then allow all translations. This is specific to diagonal/same-address reads and does not contradict product-space norm factorization or the bounded kernel in the Lean source.

The Walsh criterion and the spanning-tree-plus-anchor criterion agree on all 16,384 direction tests for three arbitrary sign banks on F₂². This is a measurable finite obstruction to discarding the common input phase. It neither transfers Liouville estimates to prime gaps nor reconstructs an absolute shtuka.

```js
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;},chi=(a,x)=>1-2*(pc(a&x)%2),sg=(v,x)=>1-2*((v>>x)&1);
let cases=0;
for(let A=0;A<16;A++)for(let B=0;B<16;B++)for(let C=0;C<16;C++){
 const g=[A,B,C],S=g.map(z=>[0,1,2,3].filter(l=>[0,1,2,3].reduce((s,x)=>s+sg(z,x)*chi(l,x),0)!==0));
 for(let a=0;a<4;a++){
  const d=g.map(z=>[0,1,2,3].map(x=>sg(z,x^a)*sg(z,x)));
  const common=d.every(v=>v.every(x=>x===d[0][0]));
  const union=S.flat(),fourier=union.every(l=>chi(l,a)===chi(union[0],a));
  const anchor=d[0].every(x=>x===d[0][0]);
  const pairs=d[0].every((v,x)=>v===d[1][x]&&d[1][x]===d[2][x]);
  if(common!==fourier||common!==(anchor&&pairs))throw Error("test");
  cases++;
 }
}console.log(cases);
```
