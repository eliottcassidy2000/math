# Sharp augmentation-only precision on mixed odd clocks

Let p be odd, s≥2, k≥1, D=p^s, and P=C_D×(C_p)^k. Use the ordinary integral clock A=Z_p[P] with σ sending each group element to its p-th power. Require that σ(U)−U^p vanish at **every nontrivial character**. Assume U(1)≡0 mod p, and demand that at least one coefficient of U survive mod p^e, e≥1.

**Exact answer within this mechanism:** The last possible passing comparison exponent is

    D(k+e−1) − (s+k).

This fills a mixed-order case between [the sharp cyclic augmentation-only bound](https://github.com/eliottcassidy2000/math/blob/65ad354c400395bc34c236e74aea0bf65a7a7ed0/research/ramanujan_rule90_sharp_augmentation_only_clock_precision.md) and the [elementary and constant-by-conductor models](https://github.com/eliottcassidy2000/math/blob/44c708a9a96732981a5f592dec10d222eb05cb94/research/ramanujan_rule90_noncyclic_augmentation_only_shell_staircase.md). In particular, C₉×C₃² has a primitive witness passing 14 digits even though the constant rational staircase there has *no* primitive witness. C₂₇×C₃² has a primitive witness passing 49 digits. No upper bound for general finite false lifts follows, because their nontrivial character errors need not be zero.

## Top-conductor gluing saves a digit

If the augmentation vanishes integrally, all character values vanish by iterating exact comparisons; Fourier inversion gives U=0. Otherwise every primitive-conductor value x satisfies x^D=U(1) in Q_p(ζ_D). For odd p any such x is a rational p-adic scalar times a D-th root of unity: choose a cyclotomic automorphism τ with exponent not 1 mod p. Its ratio τ(x)/x lies in μ_D. Twist x by a power of ζ_D to kill that ratio since τ−1 acts invertibly on μ_D. The twisted value is τ-fixed; by commutativity of the Galois group its remaining conjugate ratios are τ-fixed in μ_D and hence trivial. Write a for its integral valuation; a≥1 since the augmentation has positive valuation.

Use J for the chosen C_D generator, and K for (C_p)^k. To list primitive character orbits, choose ζ_D once and label each orbit by a representative χ_α with χ_α(J)=ζ_D and χ_α|K=α. Every such representative has the **same p-th power character**, since α^p=1. Hence all their values have the same p-th power, so relative to a reference zζ_D^b they differ only by μ_p. In the Fourier inversion numerator, at a coefficient J^u y, y∈K, its primitive trace is

    z · Σ_α Tr(ζ_D^(b−u) α(y)^(-1) · (1+Δ_α)),
    Δ_α ∈ {ζ_D^(jD/p)−1 : 0≤j<p}.

For the reference 1, the sum over α cancels unless y=0, in which case it gives p^k. Cyclotomic traces of integer powers of ζ_D are multiples of p^(s−1), so the resulting coefficient, after division by |P|, has valuation ≥a−1. Each Δ_α correction gains a full extra digit *before* summing over α: the Ramanujan sum c_D(v) equals zero off multiples of D/p, −D/p at nonzero multiples of D/p mod D, and (p−1)D/p at zero mod D. Thus c_D(v+jD/p)−c_D(v) is divisible by D. Including α(y)^(-1) just changes v by a multiple of D/p. After division by |P| the corrections have valuation ≥a−k. Every top-conductor term therefore vanishes modulo p^e whenever a≥k+e.

For lower nontrivial conductor p^d, 1≤d<s, the exact power chain gives valuation p^(s−d)a. Trace contributes another d−1 digits and inversion spends s+k. If a≥k+e, put j=s−d≥1; since p≥3 and k+e≥2, p^j(k+e)≥k+e+j+1. So these shells also vanish modulo p^e. The augmentation contribution has valuation Da−s−k≥e. Therefore a surviving coefficient forces a≤k+e−1. The actual equation error is its pure augmentation projector with residual scalar U(1)−U(1)^p, of valuation Da. Division by |P| yields the upper bound.

## A p-phase witness attains it

Take a=k+e−1 and start with the constant scalar on each order-p^d shell w_d=p^(a p^(s−d)), including d=0 for the augmentation. Its integral representative is

    U_0=w_s + Σ_(j=0)^(s−1) (w_j−w_(j+1)) E_(p^j P),

where E_H is the normalized subgroup sum. For j≥1, |p^jP|=p^(s−j), and the numerator valuation a p^(s−j−1)≥s−j. At j=0 the needed inequality is a p^(s−1)≥s+k, which follows from a≥k≥1, p≥3, s≥2. Hence U_0 is integral. Add the exact marked phase change

    U=U_0 + p^a (J^(D/p)−1) E_K.

The correction is integral because a≥k. It is supported spectrally only on primitive C_D characters trivial on K: all other characters either kill E_K or kill J^(D/p)−1. There it multiplies w_s by a p-th root of unity, making no change to the p-th power or any lower comparison. The augmentation is unchanged. On the coefficients with any fixed y≠0 in K, U_0 has a constant value across the C_D coordinates (only the j=0 term contributes). The correction gives opposite entries of magnitude p^(a−k)=p^(e−1) at two coordinates and zero at the others. Such a nonconstant residue mod p^e cannot cancel the constant everywhere. Thus a coefficient survives, at the exact comparison valuation claimed.

## Literal convolution replay

```js
function check(p,s,k,e){
 const D=p**s,Q=p**k,n=s+k,N=D*Q,a=k+e-1,P=BigInt(p);
 const dims=[D,...Array(k).fill(p)];
 const decode=x=>dims.map(b=>{const v=x%b;x=Math.floor(x/b);return v;});
 const encode=t=>t.reduceRight((x,z,j)=>x*dims[j]+z,0);
 const V=Array.from({length:N},(_,i)=>decode(i));
 const w=Array.from({length:s+1},(_,j)=>P**BigInt(a*p**(s-j)));
 const U=V.map((v,i)=>{
  let x=i===0?w[s]:0n;
  for(let j=0;j<s;j++)if(v.every((z,l)=>z%(l?(j?p:1):p**j)===0)){
   const m=P**BigInt(j?s-j:n);
   if((w[j]-w[j+1])%m)throw Error('integrality');
   x+=(w[j]-w[j+1])/m;
  }
  if(v[0]===D/p)x+=P**BigInt(a-k);
  if(v[0]===0)x-=P**BigInt(a-k);
  return x;
 });
 let z=Array(N).fill(0n);z[0]=1n;
 for(let l=0;l<p;l++){
  const y=Array(N).fill(0n);
  for(let i=0;i<N;i++)if(z[i])for(let j=0;j<N;j++)if(U[j])
   y[encode(V[i].map((u,d)=>(u+V[j][d])%dims[d]))]+=z[i]*U[j];
  z=y;
 }
 for(let i=0;i<N;i++)z[encode(V[i].map((u,d)=>u*p%dims[d]))]-=U[i];
 const r=D*a-n,B=P**BigInt(r);
 if(!U.some(x=>x%P**BigInt(e))||z.some(x=>x!==z[0]||x%B)||z[0]%(B*P)===0n)
  throw Error('certificate');
}
for(const x of [[3,2,1,1],[3,2,2,1],[3,2,2,2],[3,3,2,1],[5,2,1,1]])check(...x);
```

The extra information is the *shared descended character*, not merely a list of spectral heights: it restricts how top phases can differ and buys a whole digit in trace recombination. This is a finite arithmetic analogue of retaining the correspondence along a [marked Chan–Pak seam](https://github.com/eliottcassidy2000/math/blob/8d930f3dec93fa3ec178f14d6101ff3c4cdd088d/research/rule90_chanpak_sevenfold_frobenius_integral_seam_20261214.md); it is not a tournament realization, a prime-wall proof, or global descent.
