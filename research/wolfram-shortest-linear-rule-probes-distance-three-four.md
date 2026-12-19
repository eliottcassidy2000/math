# The shortest noisy probes for binary linear local rules

The [de Bruijn result](https://github.com/eliottcassidy2000/math/blob/7834b2403a865875578cc5e84c01de4b35b19655/research/wolfram-arbitrary-alphabet-shortest-probe-count.md) requires probes of every neighborhood for an *unrestricted* local truth table. For an unknown vacuum-preserving **linear** binary rule on k=2r+1 taps, r≥1, the shortest occupied span s for distinguishing one update against noisy reports is instead:

| Required Hamming distance | Shortest occupied span |
|---|---|
|1|1|
|2|2|
|3|1 plus least ℓ with ℓ+k≤2^ℓ−1|
|4|1 plus least ℓ with ℓ+k≤2^(ℓ−1)−1|

The distance-3 and distance-4 rows tolerate one wrong report, or one wrong plus one erasure, respectively. In both cases the seed span is logarithmic in k. Reports are the positions of the same spatial update, without multiple readings of one coordinate. The result also applies to the linear part of an affine rule once the background constant is separately calibrated and removed.

## Convert the probe to a short code

Write the translated seed as a binary polynomial P(x) with P(0)=1 and degree ℓ=s−1. Reversing the naming of the rule taps if needed, two distinct rules differ in their outputs by P Q for a nonzero binary polynomial Q with degree <k. The observed nonzero prefix fits n=ℓ+k positions. Thus all output differences form the length-n dimension-k code of polynomial multiples of P. Its parity-check columns are the residues 1,x,…,x^(n−1) in the ℓ-dimensional quotient by P. This converts two-bit and three-bit output ambiguity into repeated columns and additive triangles, respectively. The impulse gives distance 1; P=1+x gives distance 2 and an impulse cannot give it.

### Distance three

For ℓ≥1 none of the columns is zero, since x is a unit. No two agree exactly if the multiplicative order of x modulo P is at least n. A degree-ℓ binary polynomial with nonzero constant has order at most 2^ℓ−1, attained by any primitive irreducible of degree ℓ. For the upper bound on order, decompose P into powers f^a of irreducibles of degree u. The primary order divides (2^u−1)·2^ceil(log₂ a), at most 2^(ua)−1, and the product of the primary bounds is at most 2^ℓ−1. Hence the first feasible degree is as stated.

### Distance four

Distinct nonzero columns with no zero-sum triple form a sum-free set S in the additive quotient space. For s∈S, the sets S and S+s are disjoint, so n≤2^(ℓ−1). If equality holds, they are complementary for every s∈S. Fix s₀∈S; all translations by the half-size set S+s₀ stabilize S, so S+s₀ is the full stabilizer and an index-two subspace. Consequently S is an affine hyperplane on which some linear form is constantly 1. As n≥ℓ+1, applying this form to the polynomial relation among powers 1 through x^ℓ forces P(1)=0.

For ℓ≥4, a modulus divisible by x+1 has order at most 2^(ℓ−1)−1. Indeed, for P=(x+1)^a R of residual degree b≥1, the order is at most 2^ceil(log₂ a)(2^b−1)≤2^(ℓ−1)−1; if b=0 the order is 2^ceil(log₂ ℓ), also at most that bound. The remaining degrees ℓ<4 cannot pass the half-size bound with k≥3. Thus the exact half-size boundary is impossible. Conversely take P=(x+1) times a primitive polynomial of degree ℓ−1. It has order 2^(ℓ−1)−1, preventing weight two below the given n, and every product has even weight, preventing weight three. This proves the sharp span.

For r=1 the two minimal spans are 4 and 5 (only two minimizers in each case); for r=2 they are 5 and 6. The replay checks all seed polynomials up to the first successful span for r=1,…,6, within the mathematical linear-rule experiment.

Archive connections: the unrestricted de Bruijn count identifies the expensive information discarded by linearity; [the row-73 simplex bases](https://github.com/eliottcassidy2000/math/blob/61b47a9dbc8e240cc1f8e50014b5cd0c25398303/research/gilbreath-row73-all-noisy-report-distances.md) suggest pricing the observed difference space rather than all possible source addresses; [the marked order and integral lift](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) suggests separating absence of a repeated column from the extra parity needed for a three-term obstruction. This is a proof about one-update rule identification, not about the central sequence of a nonlinear rule.

~~~js

function product(p,q){
 let v=0;for(let j=0;q;q>>=1,j++)if(q&1)v^=p<<j;return v;
}
const wt=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
function scan(k,d){
 for(let s=1;s<12;s++){
  const a=[];
  for(let j=0;j<(s===1?1:1<<Math.max(0,s-2));j++){
   const p=s===1?1:1|(1<<(s-1))|(j<<1);
   let ok=true;for(let q=1;q<(1<<k);q++){if(wt(product(p,q))<d){ok=false;break;}}
   if(ok)a.push(p);
  }
  if(a.length)return [s,a];
 }
}
const s3=k=>{let l=0;while(2**l<=l+k)l++;return l+1;};
const s4=k=>{let l=4;while(2**(l-1)-1<l+k)l++;return l+1;};
let out=[];
for(let r=1;r<=6;r++){
 const k=2*r+1,u=scan(k,3),v=scan(k,4);
 if(u[0]!==s3(k)||v[0]!==s4(k))throw Error("radius "+r);
 out.push([r,u[0],u[1].length,v[0],v[1].length]);
}
console.log(JSON.stringify(out));
~~~
