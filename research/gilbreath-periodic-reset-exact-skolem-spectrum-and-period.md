# Periodic reset controls have an exact Skolem spectrum and least modular period

Start from the [top-two Gilbreath reset formula](https://github.com/eliottcassidy2000/math/blob/f3f9dfb8a4bdc0a378e1772637b6d73b916ea23d/research/gilbreath-periodic-upper-reset-controls-force-composites.md). Rebase after the choice bit b_t becomes periodic of period L and write b on all integer indices. Let p₀ be the rebased endpoint, and x₀,…,x_(m−1) the initial divided even drivers, wall outward. This analyzes the supplied upper-reset rail, not the actual consecutive prime sequence.

Write the Fourier expansion b_t=Σ_(λ^L=1) a_λ λ^t and set x_m=0. For all t≥1 the endpoint has the exact exponential-polynomial expression

    p_t = P(t) + Σ_(λ≠−1) 2 a_λ λ^(-1)(1+λ^(-1))^m (1+λ)^t,

    P(t) = p₀ + 2 Σ_(k=0)^m binom(m+t,k)
                    [ Δ^(m−k)x₀ − b_(k−m−1) ].

In particular the initial driver tests for removing polynomial degrees are **successive forward differences**, not arbitrary coordinate masks. Every nonzero control mode λ except −1 survives on the endpoint rail. The alternating mode is annihilated in the exponential spectrum; it can still affect P. For example this explains why the alternating from-(2,3) rail is exactly 2^t+3 while a constant upper choice gives 2^t+1. Different periodic schedules with other live Fourier modes cannot have just those same exponential modes.

## Completing the binomial coefficient row

In the previous binomial formula, one character λ contributes

    Σ_(0≤r<t) λ^r binom(m+t,t−1−r)
      = λ^(-1)(1+λ^(-1))^m (1+λ)^t
          − Σ_(0≤k≤m) λ^(k−m−1) binom(m+t,k).

Indeed put j=t−1−r, complete j to the whole binomial row, then write k=m+t−j in the removed tail. The formula also removes the exponential term at λ=−1 for t≥1. Summing the removed tail over characters produces exactly b_(k−m−1). For the seed-driver term, take the coefficient of z^(m−j) in (1+z)^(m+t)(1+z)^(-j−1). The coefficient of binom(m+t,k) is then (−1)^(m−k−j) binom(m−k,j), the ordinary forward-difference stencil. This proves the identity also when the initial list is empty.

Over the rationals a whole primitive-root order is live whenever one Fourier coefficient of that order is nonzero. So the minimal characteristic polynomial over Q for the t≥1 tail is the product of Φ_d(X−1) over those live orders d≠2, multiplied by (X−1)^(1+deg P) if P is not zero. The distinct exponential bases are never 1; they cannot cancel the polynomial part. This is a [torsion-phase Skolem comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b2a8fc43b764e6909d98baa6dd2a5229655ac06c/sources/skolem-torsion-prime-quotient-exact-rank-phase-frontier.md) in the reverse direction: here the periodic control determines the actual exponential bases, rather than using root-of-unity ratios to simplify given bases. No non-torsion Skolem decision follows.

## Least period at an odd prime not dividing the control period

Fix an odd prime ℓ∤L. Work in a finite field containing the L-th roots, and mark the control Fourier coefficients which remain nonzero there. Let Q₀ be the least common multiple of the multiplicative orders of 1+λ over the live modes other than −1. For the polynomial part, let a be the least nonnegative integer for which all its binomial coefficients at indices k≥ℓ^a vanish mod ℓ (absorbing p₀ into the index-zero coefficient). The **least period** of the t≥1 endpoint tail mod ℓ is

    ℓ^a Q₀.

For the polynomial part, Lucas gives period ℓ^a. A smaller period must divide ℓ^a; invariance under ℓ^(a−1) would make the function independent of the top digit. The binomial basis on 0,…,ℓ^a−1 is unit triangular, and the smaller-digit subspace consists exactly of coefficients at indices below ℓ^(a−1), so this cannot happen. For each exponential mode the least period is its multiplicative order. A common period cannot trade errors between these components: the exponential bases are distinct, nonzero and not 1, and the polynomial component is killed by a power of the difference operator T−1. The annihilators are pairwise coprime, so applying their Bézout projectors separates the modes. For example the pure upper rail mod 7 has period 3 rather than the original common-period upper bound 42. The prime-divisor recurrence argument still applies, with the least period in place of that upper bound.

## Exact replay

The script validates the spectral formula in a split finite field, across five control schedules, four seed-driver lists and 35 steps.

```js

const bin=(n,k)=>{if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};
const mod=(x,p)=>(x%p+p)%p;
const pow=(x,k,p)=>{let y=1n;while(k){if(k&1)y=y*x%p;x=x*x%p;k>>=1;}return y;};
function formula(p0,x,b,t,p,z){
 const m=x.length,L=b.length;
 let E=0n,R=p0;
 for(let j=0;j<L;j++){
  const v=pow(z,j,p);if(v===p-1n)continue;
  const inv=pow(v,Number(p-2n),p);
  const a=b.reduce((sum,x,k)=>sum+x*pow(inv,k,p),0n)*pow(BigInt(L),Number(p-2n),p)%p;
  E+=a*inv*pow(1n+inv,m,p)*pow(1n+v,t,p);
 }
 for(let k=0;k<=m;k++){
  const d=m-k;
  const s=Array.from({length:d+1},(_,j)=>(-1n)**BigInt(d-j)*bin(d,j)*(x[j]??0n)).reduce((a,b)=>a+b,0n);
  R+=2n*(s-b[Number(mod(BigInt(-d-1),BigInt(L)))])*bin(m+t,k);
 }
 return mod(R+2n*E,p);
}
let checks=0;
for(const B of [[1n],[1n,0n],[0n,1n,1n],[0n,1n,0n,1n],[0n,0n,1n,1n,0n,1n]]){
 const p=97n,L=B.length;
 const z=Array.from({length:96},(_,j)=>BigInt(j+1)).find(x=>pow(x,L,p)===1n&&Array.from({length:L-1},(_,j)=>j+1).every(j=>pow(x,j,p)!==1n));
 for(const q of [[],[1n],[2n,0n,3n],[0n,2n,5n,9n,17n]]){
  let x=q,s=3n;
  for(let t=1;t<=35;t++){
   let b=B[(t-1)%L],v=b;
   s+=2n*(b+x.reduce((a,b)=>a+b,0n));x=[b,...x.map(y=>v+=y)];
   if(mod(s,p)!==formula(3n,q,B,t,p,z))throw Error("spectral formula");
   checks++;
  }
 }
}
if(checks!==700)throw Error("census");

```
