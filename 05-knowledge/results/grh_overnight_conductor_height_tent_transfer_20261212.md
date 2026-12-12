# Overnight GRH checkpoint 12: conductor–height transfer for signed prime packets

**Unconditional, for the actual prime products.** Moving the center of an already smoothed prime moment through a tent window gives an explicit stability bound. With character averaging, the required center scale is smaller by a full factor of the prime conductor. Without character averaging the bound holds separately for each character, at the longer scale. Removing the principal row has a distinct, exact correction. This is a moment and sign theorem, not cancellation at a prescribed height.

## The retained data

Use the prime-product setup in [checkpoint 11](grh_overnight_character_centered_ratio_gram_and_signs_20261212.md): products of K primes in (Y,2Y], M=(2Y)^K, nonnegative symmetric off-diagonal weights b(r) on reduced positive rational ratios r≠1, with |numerator−denominator|≤H<Y when b(r)>0. Assume at least one such ratio. For prime q>2Y and a character χ mod q set

    Fχ(t)=Σ_r b(r) χ(r) exp(−it log r).

By inverse symmetry this is real. It is the signed off-diagonal after smoothing around center t, not the signed integral of an unsmoothed prime count. In the jth power, aggregate by **rational equality** first: d_j(u)=Σ_{r₁…rⱼ=u} b(r₁)…b(rⱼ), B_j=Σ_u d_j(u)². Numerator and denominator of each reduced u are at most M^j and remain units at q. B_j is precisely the 2jth independent-prime-circle moment, by orthogonality of distinct exponent vectors.

## Every center, with an explicit error

Let t be sampled with density (1−|t−t₀|/U)₊/U. Set a=U/M^(2j), and E(z)=min(8/z,14/z²). Uniformly in t₀:

* Each fixed χ: |E_t |Fχ(t)|^(2j) − B_j| ≤ E(a) B_j.
* All characters: |E_{χ,t} |Fχ(t)|^(2j) − B_j| ≤ E(qa) B_j.
* Primitive characters: the error is at most B_j [(q−1)E(qa)+E(a)]/(q−2), in particular 16 B_j M^(2j)/(U(q−2)).

Indeed the multiplier for a frequency difference ξ is exp(−it₀ξ) sinc²(Uξ/2). For distinct reduced u=A/B and v=C/D it has |ξ|≥|AD−BC|/max(AD,BC) ≥ M^(−2j). Equality of the residues u and v makes the nonzero numerator a multiple of q, so the separation is at least q M^(−2j). Character averaging keeps exactly those residue buckets. Within a δ-separated bucket, the absolute off-diagonal row sum is at most 2Σ_{l≥1}min(1,4/(Uδl)²)≤min(8/(Uδ),14/(Uδ)²), by the integral bound and the convergent square sum. The inequality 2|c_i c_j|≤|c_i|²+|c_j|² gives the stated bounds. At a prime, primitive means all except the principal. Subtract the principal moment *before* normalizing by q−2; its off-diagonal term is not subject to the q-separated bound.

## A two-sign consequence for a fixed character

Write σ²=B₁ and D=B₂^(1/4)/σ≥1. In any center interval with U≥64 max(M⁴,D M²), both tails of Fχ(t) carry tent probability at least 1/(4096 D⁴) at distance σ/(256D²) from zero. This holds for every fixed χ, including complex primitive rows, regardless of its value at the center.

For the mean, the nonzero individual frequencies on either side of zero have kth absolute value ≥k/M². Cauchy–Schwarz against the sinc² multiplier gives |E_t Fχ|≤6σ(M²/U)²≤σ/(512D²). The second and fourth moment bounds show that centering leaves standard deviation ≥σ/2 and fourth norm ≤2Dσ. If a centered random variable has standard deviation s and fourth norm ds, interpolation gives E|X|≥s/d²; each of its positive and negative parts therefore has mean ≥s/(2d²). Dropping values of magnitude <s/(4d²) and applying Cauchy–Schwarz gives tail probability ≥1/(16d⁴) in each direction. Here d≤4D. The same argument for the joint bank uses E_{χ,t}Fχ=0 (no individual supported ratio is 1 mod q by H<q) and Uq≥64M⁴. In particular, if q−1>8192D⁴, neither sign in the joint bank can all be in the principal and unique quadratic rows. Checkpoint 11 bounded D≤3^K for these packets. The displayed bounds do not require that hypercontractive estimate.

This gives a way to **retain** the exact frequency energy while changing the observational perspective. It controls means over center intervals, but cannot bound an adversarial center t₀ itself. The prime-only fixed-character Type II estimate at the height needed for GRH remains open in this program.

## Reproducible finite check

This standalone JavaScript uses actual prime products, triangular frequency weights, rational collision grouping, and exact BigInt cross determinants. Across three nonempty windows it checks 240 choices of moment order, prime modulus, center, and width; 108 have proper within-residue collisions, including 72 fourth-moment cases. The numerical comparisons check the bounds, not their proof.

```js

function run(Y,K,T){
const primes=Array.from({length:Y},(_,i)=>Y+i+1).filter(n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1});
let prod=new Map([[1,1]]);
for(let j=0;j<K;j++){let a=new Map;for(const [n,c] of prod)for(const p of primes)a.set(n*p,(a.get(n*p)||0)+c);prod=a}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mul=(a,b)=>{const d=gcd(a[0]*b[0],a[1]*b[1]);return [a[0]*b[0]/d,a[1]*b[1]/d,a[2]*b[2]]};
const r=[];
for(const [a,c] of prod)for(const [b,d] of prod){const w=1-T*Math.abs(Math.log1p((a-b)/b));if(a!==b&&w>0)r.push([a,b,c*d*w])}
const base=(2*Y)**K, stats=[];
let prev=[[1,1,1]];
for(let j=1;j<=2;j++){
 const m=new Map;
 for(const a of prev)for(const b of r){const c=mul(a,b),k=c[0]+'/'+c[1];if(m.has(k))m.get(k)[2]+=c[2];else m.set(k,c)}
 const d=[...m.values()];prev=d;
 const B=d.reduce((s,x)=>s+x[2]**2,0);
 for(const q of [43,47,101,257].filter(q=>q>2*Y)){
  for(const U of [1,base**(2*j)/q,64*base**(2*j)/q,64*base**(2*j)]){
   for(const t of [0,13,12345]){
    let all=0,principal=0,hits=0;
    for(let a=0;a<d.length;a++)for(let b=0;b<a;b++){
      const [A,C,v]=d[a],[D,E,w]=d[b],det=BigInt(A)*BigInt(E)-BigInt(D)*BigInt(C);
      const log=Math.log1p(Number(det)/(D*C)),x=U*log/2;
      const term=2*v*w*Math.cos(t*log)*(Math.sin(x)/x)**2;
      if(det===0n || Math.abs(log)+1e-15<1/base**(2*j))throw Error('spacing');
      principal+=term;
      if(det%BigInt(q)===0n){if(Math.abs(log)+1e-15<q/base**(2*j))throw Error('q spacing');all+=term;hits++}
    }
    const prim=((q-1)*all-principal)/(q-2), bound=z=>Math.min(8/z,14/z**2)*B, a=U/base**(2*j);
    if(Math.abs(principal)>bound(a)+1e-8 || Math.abs(all)>bound(q*a)+1e-8 || Math.abs(prim)>((q-1)*bound(q*a)+bound(a))/(q-2)+1e-8)throw Error('moment');
    stats.push({j,q,U,t,hits,ratios:d.length,all,principal,B});
   }
  }
 }
}
return stats
}

const rows=[[20,2,50],[21,1,4],[40,1,5]].flatMap(a=>run(...a));
console.log(rows.length,rows.filter(x=>x.hits).length,
            rows.filter(x=>x.j===2&&x.hits).length);
```
