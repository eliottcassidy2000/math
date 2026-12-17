# One commuting-tuple count recovers a Heisenberg field partition

[Shannon’s field-partition theorem](https://github.com/eliottcassidy2000/math/blob/5055512e4dc6c802ff3e3886dc6a00dd026e0800/research/heisenberg-latin-field-partition-first-permutation-gap.md) recovers a hidden partition using permutation actions into symmetric groups. Here one different aggregate read suffices: count commuting tuples in the source group. It is again independent of a frame and does not need the source labels. Tuple length and named permutation degree are distinct resources.

Fix odd p, total degree D, and a partition λ of D. Write Gλ=∏ UT₃(F_(p^d)) over its parts. Let C_r(λ) be the number of ordered r-tuples of pairwise commuting elements; equivalently the number of homomorphisms from the elementary abelian group C_p^r. Then for every r with **p^(r−1)>D**, C_r alone determines λ. In particular r=2+floor(log_p D) suffices. This is an upper bound, not an assertion that small fixed r necessarily fails.

## Counting and decoding

In one factor of size q³, r commuting elements have projected vectors in one common F_q-line unless all their vectors are zero. The number of projected tuples is (q+1)(q^r−1)+1, since distinct lines only overlap in the all-zero tuple. Independently there are q^r central choices. Thus

    C_r(λ) = ∏_d q^r[(q+1)q^r−q],  q=p^d.

For r≥2, its exact valuation at p is (r+1)D. Divide this power out. The resulting unit is ±1 mod p. Multiply by its sign mod p to obtain the normalized unit

    V_r(λ) = ∏_d [1−(1+p^d)p^((r−1)d)].

Consider two distinct partitions with the same total D. Write a for the smallest degree at which multiplicities differ; call their difference Δ. Divide out all common parts. The quotient of normalized units has one smallest factor raised to Δ, and every higher factor is 1 modulo p^((r−1)(a+1)). For the smallest factor raised to Δ, odd-prime lifting of the exponent gives exact valuation (r−1)a+v_p(Δ) for the difference from 1. It is strictly below the valuation of every later contribution, since 0<|Δ|≤D<p^(r−1). This proves separation, and also shows exactly which digit first changes:

    v_p(V_r(λ)−V_r(μ)) = (r−1)a + v_p(Δ).

The same reasoning gives a sequential decoder. Once smaller factors are stripped, the residue modulo p^((r−1)(d+1)) gives the multiplicity of part d modulo p^(r−1), because its unit has that exact order in the relevant principal-unit quotient. This uniquely specifies the actual multiplicity in [0,D]. It suffices to go through floor(D/2); at most one larger part remains, fixed by the known total. Alternatively, since a is at most floor(D/2) (otherwise the unequal residual partitions could each have at most one part and equal totals), the first (r−1)floor(D/2)+floor(log_p D)+1 normalized p-adic digits already suffice.

For p=3, just counting pairs distinguishes (1,1) from (2): **88,209 vs 64,881**. For (2,2) versus (4), the counts are **4,209,544,161 vs 3,529,299,681**. Adjoining C2 multiplies the unrestricted commuting-tuple count by 2^r, so the read also works on those exterior-homology twins; the maps from C_p^r into C2 are trivial. By contrast the [unmarked dyadic exterior homology tower](https://github.com/eliottcassidy2000/math/blob/a633abf3ab85acf1c102bc3ae2f85d45b1142887/research/heisenberg-latin-exterior-homology-towers-still-indistinguishable.md) agrees. The read keeps the source commutator test before taking an aggregate. It is not a scalar additive pressure value or a claim that an isothermal chart realizes the source group.

## Replay

The residue decoder was checked on 58,960 partitions across p=3,5,7,11 and 2≤D≤27. This checks the normalization and modulus, not the repeated-tuple count by exhaustive enumeration in the large groups.

```js
function* parts(n,a=1){if(!n){yield [];return;}for(let i=a;i<=n;i++)for(const t of parts(n-i,i))yield [i,...t];}
const power=(p,d)=>BigInt(p)**BigInt(d);
function V(p,ds,r){return ds.reduce((m,d)=>m*(1n-(power(p,d)+1n)*power(p,(r-1)*d)),1n);}
function C(p,ds,r){const D=ds.reduce((x,y)=>x+y,0);return (-1n)**BigInt(ds.length)*power(p,(r+1)*D)*V(p,ds,r);}
const val=(x,p)=>{if(!x)return Infinity; p=BigInt(p);let v=0;while(x%p===0n){v++;x/=p;}return v;};
let cases=0;
for(const p of [3,5,7,11])for(let D=2;D<=27;D++){
 let k=0;while(p**(k+1)<=D)k++;
 const r=k+2, q=power(p,(r-1)*Math.floor(D/2)+k+1);
 const seen=new Map();
 for(const ds of parts(D)){
  const w=((V(p,ds,r)%q)+q)%q;
  if(seen.has(w))throw Error(p+':'+D+':'+ds+':'+seen.get(w));
  seen.set(w,ds);cases++;
 }
}
console.log(cases);
for(const [p,ds,es] of [[3,[1,1],[2]],[3,[2,2],[4]]]) console.log(p,ds,es,String(C(p,ds,2)),String(C(p,es,2)));

```
