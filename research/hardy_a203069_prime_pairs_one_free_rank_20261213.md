# Adding one exact rank for free in the prime-pair frontier

Count literal unordered prime-sum repair pairs, not distinct (XOR difference, sum) records. By the [multiplicity correction and moving-kernel lower bound](https://github.com/eliottcassidy2000/math/commit/6075677e1bebcb36852cd5faf30ef8563364c55e), if the limiting actual-step fraction α>0 has t nonzero binary digits, the prime-pair coefficient in units q/log q is at least 2^(t−1), independently of the rank. This note attains that lower bound not only at exact rank t, but also at **exact rank t+1** along infinitely many widths. The latter does not follow by optimizing under a rank cap.

## A general zero-prime extension

Take any fixed binary kernel W supported below bit H, where H≥1. Write q=2^n, n>H, put m=2^H, and extend W by the even mask g=q−m, which flips every high bit and no low bits. Its support is disjoint from W, so rank increases by one. For d∈W odd, a pair of difference g XOR d has low coordinates v and v XOR d and complementary high coordinates. Its sum is therefore
`q + δ,   δ = v+(v XOR d)+2−m.`
There are only finitely many δ, all odd, with |δ|<m+1. Fix n₀=H+1 and choose an odd prime factor p_δ of 2^n₀+δ. All exist because the base integers are odd and >1. Take L to be the least common multiple of their orders of 2. Whenever n≡n₀ mod L and n is sufficiently large, each p_δ divides q+δ and is smaller than it. Thus the added odd coset has **exactly zero** prime-sum pairs. The fixed odd masks of W are unchanged.

Infinitely many widths suffice: n runs in an arithmetic progression and can be much larger than n₀. At other widths no perfect added coset is asserted.

## Consequence for actual successor fractions

Let I be the set of nonzero digit positions in α=Σ_{k∈I}2^(−k), and take W to span the prefix masks 2^k−1 for k in I. All prefix masks are linearly independent, so W contains exactly the named prefix masks and no others. At large n the added coset can only contribute prefix masks whose highest bit is n−1, which changes natural successor density by at most 2^(−n). The actual-to-natural comparison in the [macroscopic prime-price result](https://github.com/eliottcassidy2000/math/blob/91737ce28cf1f0f4bfff366ce0093fe37fdc6888/05-knowledge/results/shannon_a203069_macroscopic_prime_price_20261213.md) then gives limiting actual fraction α. Each of the 2^(t−1) fixed odd masks contributes one unit by the fixed-progression prime number theorem and exact sum multiplicity; the new odd masks contribute none along the progression. Hence the optimal liminf at exact rank t+1 is 2^(t−1). A family defined at every sufficiently large dyadic width can still achieve that liminf by using the same reflected kernel off the certificate progression, as its coverage limit remains α. 

More generally, at rank r>t, first adjoin r−t−1 fixed even independent vectors above all named prefixes, chosen inside the span of the original H-bit address extension with a zero spacer bit immediately above the largest named prefix (each added vector can be a singleton above the spacer). This creates no extra prefix in the enlarged fixed space. Then adjoin the moving reflector above the resulting fixed width. The same argument yields an upper bound 2^(r−2) on the optimal liminf. Closing the gap for r≥t+2 is separate.

## Replay

At q=512 retain fixed shifts 1 and 3 (coverage tending to 3/4). The high reflector adds odd shifts 509 and 511, both with zero prime-sum pairs at that board, whereas the fixed shifts contribute 88 and 90. The 512 board is a small direct example, not evidence for the unbounded assertion by extrapolation. The replay also checks 341 modular certificates for nonempty sets of prefixes through bit five.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
const factor=x=>{for(let p=2;p*p<=x;p++)if(x%p===0)return p;return x};
function ord(p){let h=1n,x=2%p;while(x!==1){x=2*x%p;h++;}return h;}
function power(h,p){let a=2n,b=1n,pb=BigInt(p);while(h){if(h&1n)b=b*a%pb;a=a*a%pb;h>>=1n;}return Number(b);}
let checks=0;
for(let I=1;I<32;I++){
 let W=[0],H=0;
 for(let k=1;k<=5;k++)if(I>>(k-1)&1){H=k;W.push(...W.map(d=>d^(2**k-1)));}
 const m=2**H,n0=BigInt(H+1),delta=new Set();
 for(const d of W)if(d&1)for(let v=0;v<m;v++)delta.add(v+(v^d)+2-m);
 const p=new Map([...delta].map(d=>[d,factor(2*m+d)]));
 let L=1n;for(const f of p.values())L=lcm(L,ord(f));
 for(const [d,f] of p){if((power(n0+L,f)+d)%f!==0)throw Error("inherit");checks++;}
}
function literal(q,H,W){
 const g=q-2**H, out=[];
 for (const d of W) if(d&1) {
  let low=0,high=0;
  for(let x=0;x<q;x++)for(const j of [0,1]){
    const y=x^(j?(g^d):d),z=x+y+2;
    if(x<y&&factor(z)===z){if(j)high++;else low++;}
  }
  if(high)throw Error("not perfect");
  out.push({d,added:g^d,low,high});
 }
 return out;
}
console.log({checks,board8:literal(8,1,[0,1]),board512:literal(512,2,[0,1,2,3])});
```
