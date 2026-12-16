# Multiplicative overlap lowers the upper bound for indispensable full-wheel arms

On a prime wheel p>8, center the common seam at zero. A full width-eight mark b≠0 adds bA, with A={1,…,8}. Let B be a family of k distinct marks, each having a private residue (one visited by no other mark), and let W=|AB| count their covered nonzero residues. Then
```
k ≤ floor(329 W/623) ≤ floor(329(p−1)/623).
```
The coefficient is approximately 0.52809, strictly below the [8/15 degree count](https://github.com/eliottcassidy2000/math/blob/7351dded0b59e6d9ee52d66cb04edce43663c31c/research/gilbreath-private-hole-identity-minors-and-arity-bounds.md). The bound needs no particular prefix and applies to any minimal obstruction with full masks. The [quadratic construction](https://github.com/eliottcassidy2000/math/blob/6cd88daec099c2667c96a65ef59daa3e47a823c7/research/gilbreath-fixed-ratio-quadratic-full-private-bank-density.md) gives a lower example of (p−3)/2 on certain primes; the true maximum between the bounds is not known here. At p=1609 the result narrows the interval to 803–849.

## Fully covered residues force intermediate overlaps

Let D denote the residues of multiplicity eight, M those of multiplicities two through seven, and P those of multiplicity one. Multiplicities count how many of the translates aB contain the residue. Since B is one of these translates, D⊂B. Write d,m,u for their respective cardinalities. The key is **d≤5m**.

Because each of a=2,3,4 maps two or more distinct elements of A back to A, every residue in aD lies in at least two translates. Hence aD misses P, and |aD∖D|≤m. The same conclusion about missing P is immediate for a=1.

Every mark b∈D needs a private residue. For a private residue x=6b or 8b from such a mark, x/2 lies in 3D or 4D, respectively. It cannot be in D (then x would be in 2D and not private), so x/2 lies in M. This is **one injection for both multipliers together**, not separate charges: the private residues are distinct and halving is injective. These witnesses contribute at most m to d.

For j=5 or 7, every x∈D∩2D has x/j and x/(2j) in B, so x/j belongs to both B and 2B. Thus among x∈D the resulting x/j outside D can belong only to M unless x∉2D. Accordingly
```
|jD ∖ D| = |D/j ∖ D| ≤ m + |D ∖ 2D| ≤ 2m.
```
The equality is obtained by multiplying the second difference by j and using equal cardinalities of D and jD. All private residues from jD lie in jD∖D. The two remaining multipliers therefore contribute at most 4m. Choosing one private witness per b∈D proves d≤5m.

## Turn the overlap defect into an arity bound

Each mark accounts for eight incidences, and each mark needs its own multiplicity-one residue, so u≥k. The first count gives
```
8k ≤ u+7m+8d = W+6m+7d ≤ W+41m.
```
In the other direction, subtract the incidence total from 8W. Single-hit residues cost seven each, and intermediate residues cost at least one each, so
```
8W−8k ≥ 7u+m ≥ 7k+m.
```
Thus (8k−W)/41≤m≤8W−15k. Rearranging gives 623k≤329W. The gain over the regular incidence bound comes from the repeated multipliers of the actual stencil, not from a further assumption about the common stem or a restriction to quadratic cosets.

## Archive draws

The [null-address core card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-bank-null-address-core.md) points to treating the fully covered core separately from boundary addresses. [Sort-flow boundaries](https://github.com/eliottcassidy2000/math/commit/0c2dec61de5044e5e47786cdcffc934169cb52a5) motivate tracking a boundary under a dilation rather than treating the slots independently. [Orbit landing multiplicity](https://github.com/eliottcassidy2000/math/commit/71528c44fbbc0761bfa175c6699e6111df1635e2) motivates distinguishing one-hit from saturated residues. The [two-step saturation ceiling](https://github.com/eliottcassidy2000/math/commit/1d48f80b224e06f51a12e24d9cd4973b15b9b544) suggests looking for the common half-address in the two nominally different moves. Here halving is literal modulo p. No result on consecutive primes follows.

### Exhaustive small wheel replay (Node.js)

The replay assumes only a private residue per mark, not an actual prefix. It tests every mark subset at the first four odd primes above eight.
```js

const a=[1,2,3,4,5,6,7,8];
function check(p){
 let bank=[...Array(p-1)].map((_,i)=>a.map(x=>x*(i+1)%p));
 let counts=new Uint8Array(p), rows=[], largest=0;
 function dfs(i){
  if(i===p-1){
    if(!rows.every(j=>bank[j].some(x=>counts[x]===1)))return;
    largest=Math.max(largest,rows.length);
    let W=0,M=0,D=0;for(let x=1;x<p;x++)if(counts[x]){W++;if(counts[x]===8)D++;else if(counts[x]>1)M++;}
    if(D>5*M||623*rows.length>329*W)throw Error(JSON.stringify({p,rows,W,M,D}));
    return;
  }
  dfs(i+1);
  rows.push(i);for(let x of bank[i])counts[x]++;
  dfs(i+1);
  rows.pop();for(let x of bank[i])counts[x]--;
 }
 dfs(0);
 return largest;
}
const r=[11,13,17,19].map(check);

if(String(r)!=="2,3,5,6")throw Error(JSON.stringify(r));
```

**Later sharp result for the original prefix.** The [half-minus-one argument](https://github.com/eliottcassidy2000/math/blob/7c78ea35823e071ceed8152ea7bfd7e7ce6e76b3/research/gilbreath-full-wheel-sharp-half-minus-one-private-cap.md) strengthens the original-prefix bound to floor((p−3)/2), matching the quadratic construction on its qualifying primes. It combines a per-multiplier count with the same route idea and uses a prefix-specific obstruction to equality. The multiplicity-defect argument above is retained as an independent bound without any fixed-prefix hypothesis.
