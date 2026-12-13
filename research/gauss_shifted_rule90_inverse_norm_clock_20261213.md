# Shifted Rule 90 inverse clocks inherit an exact ternary norm

The [shifted Petersen clock](https://github.com/eliottcassidy2000/abstract-structures/tree/main/abstract-concepts) uses the spatial shift S composed with Rule 90: the operator is I+S². Read [Fermat's time 27 and shifted readout obstruction](https://github.com/eliottcassidy2000/math/commit/6248164995c4892db8f756c79f07fb75fa98de5e) and the [unshifted time-243 result](https://github.com/eliottcassidy2000/math/commit/368e8210cd7186c0ce708c09cb39f79324f2eb91). These are exact state periods, not periodic words decoded externally.

Let λ_k be a primitive 3^k-th root in characteristic two, chosen compatibly with λ_(k-1)=λ_k³. A spatial root z gives shifted time eigenvalue λ_k precisely when z²=1+λ_k. Squaring is an automorphism, so z has multiplicative order M_k=ord(1+λ_k), independent of the primitive choice by Frobenius transitivity. The minimum shifted ring for a state of exact time 3^k is M_k, by the same odd-spectrum necessity and sufficiency as in the unshifted problem.

Let q=2^(2·3^(k-2)) for k≥2. The three conjugates of λ_k over F_q are λ_k times the three cube roots of unity. Hence
```
N_(F_(q³)/F_q)(1+λ_k) = 1+λ_k³ = 1+λ_(k-1).
M_k / gcd(M_k,1+q+q²) = M_(k-1).
```
This is a norm in the inverse problem: it sends a witness for the exact temporal order down the tower, not the direct multiplier at a fixed spatial wavelength. For p≠3 dividing q−1, the norm exponent is 3 mod p, so the p-adic exponent in M_k equals the old exponent in M_(k-1), including stable absence. At 3 the norm exponent has valuation one (q≡1 mod3), hence the 3-part increases by precisely a factor of three, starting at M_1=3. New non-3 factors can only be on the fresh cyclotomic rail q²+q+1. This is an exact ternary propagation law, not a claim the new rail is full.

| exact time | minimum shifted ring |
| ---: | ---: |
| 3 | 3 |
| 9 | 63 |
| 27 | 13797 |
| 81 | 10871635887 |
| 243 | 587537948332709778907201293 |

The 243 row saves a factor 9950006745799417075771 relative to unshifted Rule 90. That does not provide arbitrary readout: constant nonzero temporal mode λ=1 would need z=0, which is not a spatial root of unity.

## Replay
```js
const deg=x=>x.toString(2).length-1;
function rem(x,p){while(x&&deg(x)>=deg(p))x^=p<<BigInt(deg(x)-deg(p));return x}
function gcd(a,b){while(b){const t=rem(a,b);a=b;b=t}return a}
function mul(a,b,p){let x=0n;while(b){if(b&1n)x^=a;a<<=1n;b>>=1n}return rem(x,p)}
function xp(n,p){let x=1n,a=2n;while(n){if(n&1n)x=mul(x,a,p);a=mul(a,a,p);n>>=1n}return x}
const k=5,m=3**(k-1);
let P=1n<<BigInt(2*m);
for(const e of [m,2*m])for(let j=e;;j=(j-1)&e){P^=1n<<BigInt(2*m+e-2*j);if(j===0)break}
const M=(1n<<BigInt(2*m))-1n;
const ps=[3n,7n,19n,73n,163n,2593n,71119n,87211n,135433n,262657n,97685839n,272010961n];
if(xp(M,P)!==1n) throw Error("containment");
let R=M;const factor=[];
for(const p of ps){
 if(R%p!==0n)throw Error("not a factor");
 for(let d=2n;d*d<=p;d++)if(p%d===0n)throw Error("composite");
 let e=0;while(R%p===0n){R/=p;e++}factor.push([String(p),e]);
 if(gcd(P,xp(M/p,P)^1n)!==1n)throw Error("proper order "+p);
}
if(R!==1n)throw Error("incomplete");
for(const q of [3n,63n,87381n,2573485501354569n])if(M%q!==0n)throw Error("unexpected lower clock");
if(M%5n===0n)throw Error("order-three mode already present");
function pow(a,n,p){let v=1n;while(n){if(n&1n)v=mul(v,a,p);a=mul(a,a,p);n>>=1n}return v}
const expected=[3n,63n,13797n,10871635887n,587537948332709778907201293n];
let prev=0n;
for(let k=1;k<=5;k++){
 const m=3**(k-1),Q=(1n<<BigInt(2*m))|(1n<<BigInt(m))|1n;
 const group=(1n<<BigInt(2*m))-1n;
 let order=group;
 for(const p of ps)while(order%p===0n&&pow(3n,order/p,Q)===1n)order/=p;
 if(order!==expected[k-1]||pow(3n,order,Q)!==1n)throw Error("shifted order");
 if(k>1){
  const q=1n<<BigInt(2*3**(k-2));const ng=q*q+q+1n;
  const igcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
  if(order/igcd(order,ng)!==prev)throw Error("norm consistency");
 }
 prev=order;
}
console.log(expected.map(String));
```
