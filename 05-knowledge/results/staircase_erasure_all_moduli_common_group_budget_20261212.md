# Staircase erasure: no small-prime loss, but a joint-frame obstruction

**Proved for the indexed finite binary model.** Two refinements of the [staircase gauge normalizer](https://github.com/eliottcassidy2000/math/commit/27f4ac88d01471579e62f4b4ccf762d3fbd71812) and the [one-permutation budget](https://github.com/eliottcassidy2000/math/commit/8b5e93c83cdb84ede54339c73eea310fe0795703). No claim on the unindexed modular problem or an absolute base.

## 1. Reduction modulo any integer at least two preserves the complete indexed fibers

Keep the output coordinates indexed and erase a set S of interior diagonal entries of UPU. Two seams P,Q agree on the observed entries *modulo q* if and only if they agree there over the integers, for every q≥2. Thus the exact Fibonacci fiber law and frame normalizer apply at modulus two, even when individual path counts wrap.

**Proof.** The mixed-difference decoder over Z/q first gives support: the difference P−Q modulo q is a sum of balanced rectangles centered at S, since the output difference is supported on those diagonal entries modulo q. The permutation margins repair the omitted border over the same ring. Outside the union of the run bands every difference is therefore zero modulo q. But each coefficient of P−Q is −1, 0, or +1, so all outside-band differences are exactly zero over the integers. The integer fiber theorem applies: the run bands are disjoint across both shores, and in each tridiagonal band a zero-margin difference is a sum of the adjacent balanced rectangles. Therefore the indexed observed integer outputs are equal. The reverse implication is immediate. No coefficient inverse or lower bound on q beyond q≥2 is used; the proof would not work for unrestricted integer-valued seam inputs in place of permutation matrices.

## 2. Optimal erasure budget under an arbitrary group of simultaneous comparisons

Let a finite permutation group G act on the m middle ports. Fix the action, but allow the staircase order to be chosen once, common to every g∈G. Let b_T be the multiplicity of a transitive G-set type T among the orbits of the port action, where equality means isomorphism as G-sets, not just equal cardinality. The largest number of erased diagonal positions such that *every g* acts on the resulting fiber quotient is

    sum over T of |T| max(0,b_T−2).

**Upper bound.** For a fixed valid order, group the ordered triples centered at erased positions by overlap. Each component is an interval. By the frame normalizer, G moves each component by translation, fixes each position of any component it stabilizes, and preserves the marked center pattern. An orbit of ℓ-position components, with ℓ≥3, therefore consumes ℓ copies of one transitive G-set type T, one copy for each relative position. It contributes at most |T|(ℓ−2) erased centers. Summing over component orbits for a fixed T consumes at most b_T copies and pays an overhead of at least two copies whenever any such orbit is used.

**Attainment.** For every T with b_T≥3, choose isomorphisms from its copies to the same abstract G-set T. For each t∈T, put the ports over t from all b_T copies consecutively, in the same copy order. Erase the b_T−2 interior centers of each interval. Every g sends the interval of t by position-wise translation to the interval of gt. Place unused ports outside these intervals. This constructs a single common order and attains the sum. Taking a cyclic G recovers the single-permutation budget from cycle multiplicities.

**Individual tests can all pass while the joint budget is zero.** Take G=C₂×C₂ and two copies of each of its three distinct two-point quotient actions. Every nonidentity g has four fixed ports and four 2-cycles; alone it admits 4−2+2(4−2)=6 erasures. But the three transitive G-set types have multiplicity two each, so together the exact maximum is zero. The missing information is the common stabilizer of an orbit, rather than its Frobenius period for an individual element. This gives a negative control for gluing separately optimized finite frames, not for gluing with arbitrary transition data.

## Exact replay

Runs 50,360 permutation/mask/modulus cases through width six modulo 2,3,4,5 and brute-forces all orders for five group-action controls.

```js
function* perms(a,k=0){if(k===a.length){yield a.slice();return}for(let i=k;i<a.length;i++){[a[i],a[k]]=[a[k],a[i]];yield* perms(a,k+1);[a[i],a[k]]=[a[k],a[i]];}}
let checks=0;
for(let n=2;n<=6;n++){
 const I=Array.from({length:n},(_,i)=>i), pp=[...perms(I.slice())];
 for(let mask=0;mask<1<<(n-2);mask++){
  const seen=[new Map(),new Map(),new Map(),new Map()];
  for(const p of pp){
   const C=I.flatMap(i=>I.filter(j=>i!==j||!(i>0&&i<n-1&&(mask&(1<<(i-1))))).map(j=>p.slice(i+1).filter(b=>b<j).length));
   const v=C.join(",");
   for(let d=2;d<=5;d++){const mod=C.map(x=>x%d).join(","), bank=seen[d-2];if(bank.has(mod)&&bank.get(mod)!==v)throw Error([n,mask,d,p]);bank.set(mod,v);checks++;}
  }
 }
}
console.log(checks);
function brute(G){
 const m=G[0].length,I=Array.from({length:m},(_,i)=>i);let best=0;
 for(const order of perms(I.slice())){
  const inv=Array(m);order.forEach((x,i)=>inv[x]=i);
  const g=G.map(p=>order.map(x=>inv[p[x]]));
  let size=0;for(let i=1;i<m-1;i++)if(g.every(p=>p[i-1]+1===p[i]&&p[i+1]===p[i]+1))size++;
  if(size>best)best=size;
 }return best;
}
const tests=[
 [[[1,0,3,2,5,4]],2], // three copies of a 2-orbit
 [[[1,0,3,2,5,4],[1,0,2,3,4,5]],0], // same cycle sizes for first generator, two inequivalent G-sets
 [[[1,0,2,3,4,5],[0,1,3,2,4,5]],0], // two distinct 2-orbit types and two fixed points
 [[[1,0,3,2,5,4,7,6],[2,3,0,1,6,7,4,5]],0], // two copies of a 4-orbit
 [[[1,0,2,3,4,5,6],[0,1,3,2,4,5,6]],1] // includes three fixed points
];
for(const [G,w] of tests){const v=brute(G);if(v!==w)throw Error([G,v,w]);}
console.log(tests.length);

```
