# The integral Paley norm packets retain a sharp dyadic valuation signature

The [signed Paley integral fold](https://github.com/eliottcassidy2000/math/blob/a47355d3225d4d373094b8968dfa1a257a1870b9/research/paley-signed-cyclotomic-fold-integral-norm-cutoff.md) and [independent rational-target construction](https://github.com/eliottcassidy2000/math/blob/7984cae278736acbd47e0e0127fd23d29d11f312/research/gauss-dyadic-cyclotomic-integral-rational-norm-criterion.md) remove denominators for admissible rational integer targets. The folded coefficients retain an exact finite mark: **the parity of the number of odd-multiplicity prime factors on each distinct v₂(p+1) rung**. A further dyadic quotient kills the entire mark. This is about the normalized Paley construction, not all coefficients with the same relative norm, nor totally positive nonrational targets.

## One signature per valuation parity vector

Work in Z[ζ_(2D)] with D=2^d and write X for ζ. For an admissible odd integer B let η_j, 1≤j≤d, be the sum modulo two of v_p(B) over primes with v₂(p+1)=j. Use the Paley packet at each prime of odd multiplicity and the scalar square root of the remaining odd square factor. Place the unique zero of the projective row at index zero before folding, as in the original determinant-character construction.

At prime p on rung j the packet folds a length p+1 row to D_j=2^j buckets with odd multiplicity per bucket. After reducing mod 2 the signs disappear; bucket zero has even count (the unique zero), and every other bucket has odd count. Thus in the larger frame its residue is
```
1 + H_j(X),   H_j(X)=Σ_(0≤k<2^j) X^(kD/2^j).
```
Put t=1+X over F₂. The ambient ring is F₂[t]/(t^D). Since 2^j and D/2^j are powers of two, H_j=t^(D−D/2^j). These exponents are distinct and all at least D/2; any two H_j multiply to zero, including a square. Consequently the entire normalized coefficient has residue exactly
```
1 + Σ_j η_j t^(D−D/2^j).
```
This is independent of the choice of primitive generator and determinant orientation in the normalized projective packets. Taking the scalar square factor changes nothing. The formula describes the signature of admissible products, not a new way to decide admissibility without factor information. The parity η_j does not determine whether an individual prime on that rung has odd valuation: two such primes can cancel in η_j.

## Sharp readout costs and change of frame

A raw coefficient at index D/2^k in the X-frame reads y_k=Σ_(j≥k)η_j. Reading one per k reconstructs η by differences, so d reads suffice. The signatures realize all 2^d possibilities: for each j choose a prime in the reduced progression 2^j−1 mod 2^(j+1) by Dirichlet, and use products of the chosen primes. Thus d bits are necessary. In the t-frame the j-th parity first appears at jet precision D−D/2^j+1 and is lost below that precision. The quotient F₂[t]/(t^(D/2)) loses every mark. This is a quotient of the mod-2 local ring, **not** a ring homomorphism of the characteristic-zero cyclotomic fields.

Odd-power Galois changes of X permute each subgroup sum H_j and preserve the signature. Multiplication by an arbitrary root-of-unity power of X is coarser: exactly η_1 can be toggled. Indeed the ratio of any two normalized signatures lies in 1+t^(D/2)F₂[t]; among the reductions X^a=(1+t)^a of the roots, the only elements in this subgroup are 1 and X^(D/2). For a nonzero a modulo D the first term after 1 has degree 2^v₂(a), which is ≥D/2 only for the single exponent D/2. That power is 1+H_1 and toggles precisely η_1. Thus there are 2^(d−1) root-rotation classes of normalized signatures.

For fixed banks in the normalized X-frame, one erasure costs exactly 2d raw reads: every y_k must be read from two different positions. The y_1 read has exactly two representatives, X^(D/2) and the constant coefficient (with a known XOR of 1); for k≥2 its raw group has 2^(k−1) positions. Therefore one wrong raw answer cannot be corrected even from the entire raw tape: changing y_1 alone has Hamming distance two. Allow one compound parity report in addition to distinct raw reads and the exact fixed cost becomes 2d+1. Read each y twice and the XOR of all y once; this code has distance three. Conversely any coordinate y_k needs at least two raw observations if only one compound report may depend on it, since changing that y_k alone must alter at least three reports. No physical reread of a raw site is assumed.

This is a concrete counterpart to the [raw-versus-pooled geodesic budget](https://github.com/eliottcassidy2000/math/blob/8ea507f37b1784ab2bac996ee4af89e3f7ef59c4/research/geodesic-two-route-exact-single-triangle-read-cost.md) and to the [finite seam lift distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/16b8faa0b48172ffba261a9fb6350ed4830e9ea3/research/quaternion-four-residue-frames-exact-dyadic-lift-sign.md). The packet signature records a selected integral construction; it does not replace the quaternion square sign or solve real-frame gluing.

```js
function replay(max=8){
let signatures=0,orbitSizes=[];
for(let d=1;d<=max;d++){
 const D=2**d,mask=(1n<<BigInt(D))-1n, rotate=(w,k)=>((w<<BigInt(k))|(w>>BigInt(D-k)))&mask;
 const ringmul=(a,b)=>{let x=0n;for(let j=0;j<D;j++)if((b>>BigInt(j))&1n)x^=rotate(a,j);return x;};
 const H=Array.from({length:d},(_,i)=>{const u=D/2**(i+1);let a=0n;for(let j=0;j<D;j+=u)a|=1n<<BigInt(j);return a;});
 const V=new Map();for(let n=0;n<D;n++){
  let v=1n,w=1n;for(let j=0;j<d;j++)if(n>>j&1){v^=H[j];w=ringmul(w,1n^H[j]);}
  if(v!==w)throw Error("product");
  for(let k=1;k<=d;k++){const read=Number((v>>BigInt(D/2**k))&1n);let y=0;for(let j=k-1;j<d;j++)y^=(n>>j)&1;if(read!==y)throw Error("raw");}
  if(V.has(v))throw Error("rank");V.set(v,n);signatures++;
 }
 for(const [v,n] of V)for(let j=0;j<D;j++){const u=V.get(rotate(v,j)),want=j===0?n:j===D/2?n^1:undefined;if(u!==want)throw Error("rotation");}
 orbitSizes.push(V.size/2);
}
return {signatures,orbitSizes};
}
console.log(replay());
```
