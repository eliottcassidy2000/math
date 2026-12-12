# Late shared witnesses: interaction does not compress the separator

December 12, 2026. [Weil's fixed-message separator](https://github.com/eliottcassidy2000/math/commit/dbd2a81cb2626e36bdcd040d2bad67ec55edf7b2) requires a whole response antichain when a shared existential choice follows two private universal choices. The same asymptotic cost holds even for fully interactive two-party protocols with shared randomness, unlimited local computation, and bounded error. The proof is an exact restriction to Set Disjointness. Its certificate complexity is strongly asymmetric.

Let U have d≥2 possible shared responses. Alice and Bob each know an explicit, nonempty family of allowed masks, A and B. They must decide whether every A∈A and B∈B intersect, equivalent to `∀x∀y∃z [R(x,z)∧S(y,z)]`. Put H=binom(d,⌊d/2⌋).

## Exact embedding

Index the middle layer of 2^U by masks C_i, i∈[H]. From an arbitrary Disjointness input X⊂[H], Alice takes masks C_i for i∈X. From Y⊂[H], Bob takes masks U\C_j for j∈Y. Both add U as a harmless dummy to keep tables nonempty. For middle-layer masks,
```
C_i ∩ (U\C_j) = ∅  iff  C_i ⊆ C_j  iff  i=j.
```
All dummy pairs intersect. Thus the late-witness predicate returns YES exactly when X and Y are disjoint.

A deterministic one-way upper bound is to send the inclusion-minimal antichain, indexed among Dedekind's number of such states. [Kleitman's asymptotic](https://doi.org/10.1090/S0002-9939-1969-0241334-6) makes this (1+o(1))H bits. For bounded-error interaction, [Razborov's primary disjointness proof](https://people.cs.uchicago.edu/~razborov/files/dis.pdf) supplies Ω(H) bits: its comparison distribution couples two equal-size subsets through a single marked element and shows that large rectangles cannot distinguish overlap zero from overlap one without incurring substantial error. Applying the exact reduction gives Θ(H) as the true interactive cost, not only the cost of a context-independent stored summary.

## Which polarity has short certificates?

For NO a common certificate is one d-bit mask T⊂U. Alice verifies that she has an allowed mask contained in T; Bob verifies that he has one contained in U\T. A disjoint pair yields such T, and any valid certificate gives a disjoint pair. This is sharp up to O(log d) bits: the H intersecting inputs ({i},{i}) in the Disjointness restriction require H distinct NO rectangles because crossed inputs are YES.

For YES the lower bound is at least H bits even nondeterministically. The 2^H inputs (X,[H]\X) are YES, but crossing any two distinct inputs in at least one direction gives NO. No YES rectangle can cover two of them. The deterministic antichain upper bound applies to YES certificates too. In an s-bit shared separator with d=2^s responses, this separates a roughly d-bit existential failure certificate from a roughly 2^d/√d-bit universal success certificate in this communication model.

The large lower bound uses arbitrary private tables. If a table has a succinct circuit description then sending that description may be much cheaper. This is **not** a lower bound on polynomial-size quantifier simulations, and is not a separation of ordinary PH. The next transfer test is to constrain the private response families by their representation (e.g. jointly bounded-width masks or small circuits), then ask which hard rectangles are still realizable.

## Replay

A direct small check verifies the exact embedding and NO-certificate rule for all pairs of families at d=2,3,4.

```js
function verify(){
const results=[];
for (let d=2;d<=4;d++){
 const U=(1<<d)-1,pop=x=>x?1+pop(x&(x-1)):0;
 const M=Array.from({length:1<<d},(_,i)=>i).filter(x=>pop(x)===Math.floor(d/2));
 const family=(x,flip)=>[U,...M.filter((_,i)=>x&(1<<i)).map(z=>flip?U^z:z)];
 for(let x=0;x<1<<M.length;x++)for(let y=0;y<1<<M.length;y++){
  const A=family(x,false),B=family(y,true);
  const decide=A.every(a=>B.every(b=>(a&b)!==0));
  const fail=Array.from({length:1<<d},(_,i)=>i).some(z=>A.some(a=>!(a&~z))&&B.some(b=>!(b&z)));
  if(decide!==((x&y)===0)||decide===fail)throw Error(JSON.stringify({d,x,y}));
 }
 results.push([d,M.length,1<<(2*M.length)]);
}
return results;
}
console.log(verify());
```
