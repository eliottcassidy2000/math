# Erdős #592: bounded coordinate context cannot produce the negative tower witness

**PROVED for a restricted graph model. The prize problem stays open.** [Erdős #592](https://www.erdosproblems.com/latex/592) asks for the countable ordinal types α with α→(α,3)². Its first unresolved case in the finite ladder is α=ω^(ω³). [Schipperus's theorem](https://doi.org/10.1016/j.apal.2009.12.007) settles the one- and two-summand positive cases; its three-summand negative result for target 4 does not give a triangle-free witness. The historic $1,000 asks for the characterization, so solving the first case would not by itself establish that the full prize condition was met.

This uses the [THM-460 CNF presentation](../../01-canon/theorems/THM-460-rank-k-miniature-bridge.md), but proves an infinite no-go theorem for a model class, not another unmarked miniature cutoff. In particular it does not use an answer to the batched Chang instance.

## The bounded-context hypothesis

Write each x<ω^λ as a finitely supported function on λ with natural-number coefficients. The order compares the largest coordinate δ where two functions differ. For each potential split δ, prescribe F(δ)⊂δ of size at most d, where d is fixed. For a pair x,y splitting at δ, its edge may depend arbitrarily on:

- δ and the entire common upper coefficient tail beyond δ;
- the ordered two coefficients at δ; and
- both functions' coefficients on F(δ).

No invariance under translation, polynomial degree, valuation rule, XOR symmetry, or uniformity of the resulting answer at different upper tails is imposed. The **locations** in F(δ) must be fixed before looking at x,y. This models a fixed collection of extra local coordinates in a split-by-split tensor reader; it is not a bound on the general communication rank of the edge matrix.

**Theorem.** If λ=ω^m for any positive finite m, a triangle-free graph of the above form on ω^λ has an independent set of order type ω^λ.

First greedily color λ in increasing order using d+1 colors, avoiding all colors already attached to F(δ) at δ. Each monochromatic set of coordinates is then dependency-free. Some color class J has order type ω^m: at m=1 use infinite pigeonhole; inductively, in each ω^(m−1) block pick one color with the whole block's order type, then choose a color recurring in infinitely many of those blocks. Thus finite coloring has not just found a cofinal sequence; it has kept **all m exponent tiers**. Restrict both functions to support in J, using zero outside J. Every queried lower coefficient at a surviving split is now zero. Relabel the well-order J by λ; this is an ordered embedding of the finite-support CNF space, and the induced graph is **split-only**, i.e. determined by the first two bullets.

## Why the split-only theorem holds at every countable exponent

For completeness, any triangle-free split-only graph on ω^λ has a full-type independent set for any countable λ, by induction. The case λ=0 is a singleton.

- **Successor λ=η+1.** Partition by the coefficient at η. Between any two different blocks all pairs have the same color. The quotient is triangle-free since a triangle in it lifts. Infinite Ramsey gives infinitely many pairwise nonadjacent blocks. Each block inherits the split-only rule on the lower coordinates, so induction gives an independent set of type ω^η in each. Their ordered union has type ω^(η+1).
- **Nonzero limit λ.** For δ<λ and a≥1 let B(δ,a) consist of words with highest support δ and coefficient a there. It has type ω^δ and has constant adjacency from zero. If zero has neighbors in such slabs for unbounded δ, its neighborhood contains whole slabs of unbounded exponent and hence has type ω^λ. A neighborhood of a triangle-free graph is independent. Otherwise above some δ₀, zero has no neighbor in any slab. For δ₀≤δ<ε, all pairs from B(δ,1) to B(ε,1) have the same color as from zero to B(ε,1): their split is ε, common tail is zero and split digits are 0 and 1. So take an increasing cofinal sequence of δ and, by induction within each slab, independent type ω^δ. The ordered union again has type ω^λ.

Therefore a negative witness at the first open case must escape every fixed bound d of this kind, or choose its lower probes in a genuinely pair-dependent way not captured by a fixed F(δ). The proof gives no positive answer for arbitrary graphs.

## Exponent-tier finite control

In the finite exponent chart [s]^m, ask for a full lexicographic tree of branch b and depth m inside the set of selected coordinate names. If s≥(d+1)(b−1)+1, greedily color the dependency graph as above. At each deepest fiber one color has b positions; regard the fiber as carrying that color and its selected child subtree. Repeat up the m tiers. This gives a monochromatic pruned tree of **b^m ranked coordinates**, with the original tiers preserved, although specific numerical coordinate names and identical sibling lists are not guaranteed. Set coefficients outside these coordinates to zero.

On this chart, an independent binary digit tree can use all selected coordinates, with at least three available coefficient values at each split. Working top down, its two digits at a node can always be chosen nonadjacent, since the local split-digit quotient is triangle-free. The choices can vary by node. For arity b′ replace 3 by the ordinary Ramsey number R(3,b′). The construction works at specified relative split positions on the pruned chart; it is not a finite cutoff for general edge rules. The separate [cutoff for the unmarked archived grammar](heraclitus_erdos592_fixed_miniature_uniform_cutoff_20261212.md) addresses *all* graphs on that finite unmarked test; it is not the reason this bounded-context result works.

This matches the distinction in the [named wrap transfer](gilbreath_cyclic_zeckendorf_trace_compressed_fiber_transfer_erdos_20261212.md): a small transfer can be exact only for the information it retains. Here the hostile move is to delete a bounded dependency list without lowering any ordinal exponent tier. The next rung is whether a tensor read with pair-dependent indices, or an unbounded list that still admits a full-order free set, can evade this operation; the theorem already eliminates any list admitting such a free set.

## Finite replay

Deterministic checks: 2,120 selected exponent-coordinate leaves and 65,680 binary-digit leaf pairs on restricted context graphs. This illustrates the finite construction; the ordinal argument above does not depend on these checks.

```js
const R=n=>Array.from({length:n},(_,i)=>i),ck=(x,m)=>{if(!x)throw Error(m);};
let state=259;const rand=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n;};
function greedy(F,d){const c=[];for(const f of F){const seen=new Set(f.map(i=>c[i]));c.push(R(d+1).find(a=>!seen.has(a)));}return c;}
function prism(c,q,b,s,m,offset=0){
 if(!m)return [c[offset],[offset]];
 const len=s**(m-1), rows=R(s).map(i=>prism(c,q,b,s,m-1,offset+i*len));
 for(let a=0;a<q;a++){const sub=rows.filter(([x])=>x===a);if(sub.length>=b)return [a,sub.slice(0,b).flatMap(([,v])=>v)];}
 throw Error("no prism");
}
let leafChecks=0,pairChecks=0;
for(let m=1;m<=3;m++)for(let d=0;d<=4;d++)for(let b=2;b<=3;b++)for(let t=0;t<8;t++){
 const q=d+1,s=q*(b-1)+1;
 const F=R(s**m).map(i=>i?[...new Set(R(d).map(()=>rand(i)))]:[]);
 const c=greedy(F,d),[a,J]=prism(c,q,b,s,m);
 ck(J.length===b**m,"prism cardinality");
 const set=new Set(J);
 for(const i of J){ck(c[i]===a&&F[i].every(j=>!set.has(j)),"free monochrome coordinates");leafChecks++;}
 // Put a subgraph of a 5-cycle at each split, selected by prefix and guards.
 const coords=J.slice(0,Math.min(5,J.length)).reverse(), mask=new Set(coords), W=s**m;
 const pad=new Uint8Array(W);
 function edgeAt(i,prefix,x,y,guard){return ([1,4].includes(Math.abs(x-y)) && ((i+prefix+guard+x+y)%3!==0));}
 let words=[pad];
 for(const i of coords){
  const next=[];
  for(const w of words){
   const pref=w.slice(i+1).reduce((x,y)=>x+y,0),g=F[i].reduce((x,j)=>x+(mask.has(j)?w[j]:0),0);
   const [x,y]=[[0,1],[0,2],[1,2]].find(([u,v])=>!edgeAt(i,pref,u,v,g));
   for(const z of [x,y]){const n=w.slice();n[i]=z;next.push(n);}
  }
  words=next;
 }
 for(let x=0;x<words.length;x++)for(let y=x+1;y<words.length;y++){
  const a=words[x],b=words[y],i=coords.find(i=>a[i]!==b[i]);
  const p=a.slice(i+1).reduce((x,y)=>x+y,0),g=F[i].reduce((x,j)=>x+a[j]+b[j],0);
  ck(!edgeAt(i,p,a[i],b[i],g),"independent digit tree");pairChecks++;
 }
}
console.log({leafChecks,pairChecks});
```
