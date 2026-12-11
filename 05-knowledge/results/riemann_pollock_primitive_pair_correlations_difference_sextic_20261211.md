# The Pollock primitive sieve has both negative and positive pair correlations

2026-12-11. Use the [primitive grazing chart](https://github.com/eliottcassidy2000/math/commit/3f2afc7b4d8ee9a0b5fd31a009aa00cb04575b8a) and [its cubic and Artin description](https://github.com/eliottcassidy2000/math/commit/c92b509ad8d1ce95c8d8476783389988e4da411b). The one-witness factor records the number of roots of a cubic. For a translated pair of witnesses the positions of those roots matter, and the sign of the primitive correlation is not fixed.

Write E=(-3,-3,2,2,2), L=23380940352, and consider a base lift a and its translate a+hE, where h is a fixed nonzero multiple of L. For ε→0 with εY^(1/6)→∞, restrict to the same positive-carry, fixed-CRT grazing tube. Take the fraction of unfiltered base lifts for which both the base and translated lift have primitive indices. Then

    P_h = ∏_(p∤5L) [1−(2ρ_p−I_p(h))/p⁴],
    I_p(h) = |{v∈F_p: f(v)=f(v−h)=0}|,
    f(v)=750v³−450v²+25v+24.

The normalization is the unfiltered tube count. One may also require both targets to lie in the tube: it changes the fraction by o(1). If P=∏_(p∤5L)(1−ρ_p/p⁴), then

    P_L < P² < P_(13L).

The two lifts represent different actual targets there, by injectivity of the positive-chart target decoder.

## Why the two-point product is exact

At a good prime, nonprimitivity means precisely that a = t1−Ev for one cubic root v, with t=−1/5. For the translated lift the same bad residue is possible if and only if v−h is a root too. The bad residue loci therefore have union size 2ρ_p−I_p(h) in the four affine coordinates. At excluded primes neither lift can be bad: translation preserves the two short gaps and the CRT class, and at 5 the sum −1 immediately excludes equality. CRT gives the joint fraction for each finite set of primes. For the tail, a bad prime for either lift must divide both positive closing gaps, which are unchanged by hE. The same large-prime bound as in the one-point tube therefore applies uniformly in Y for this fixed shift. Translation affects the radial and transverse scaled coordinates by o(1) and preserves the short-gap coordinates exactly; thus the two tubes intersect in asymptotically their full volume.

In the depressed coordinate z=30v−6, write the monic cubic g=z³−78z+612. The squared differences of its three roots have elementary symmetric coefficients −6P, 9P², and the discriminant, for g=z³+Pz+Q. These identities follow by expanding in the elementary symmetric coefficients of the roots. Consequently, for primes p∤5L at which h is nonzero mod p, an overlap forces p to divide the *difference sextic*

    (30h)^6 − 468(30h)^4 + 54756(30h)^2 + 8214480.

The congruence alone is not a converse: a pair of roots with that difference over the algebraic closure need not be rational over F_p. At primes dividing h, I_p(h)=ρ_p independently of the sextic. Thus even when the one-point density comes from a rational Frobenius trace, shifted joint density asks for a marked difference, not just that trace.

## Explicit opposite signs

Dividing the local joint factor by the square of the one-point factor yields

    1 + (I_p(h)/p⁴−ρ_p²/p⁸)/(1−ρ_p/p⁴)².

For every p∤5L (all are at least 13) it lies between 1−10/p⁸ and 1+4/p⁴. At 13 the cubic has three roots. For h=13L, all three overlap and the ratio at 13 is greater than 1+2/13⁴. The entire possible negative correction from p>13 is at most 10 Σ_(n≥14) n^(−8) ≤10/(7·13^7), too small to overturn that strictly positive factor. This gives P_(13L)>P².

For h=L the exact finite check below shows I_p(L)=0 at every p≤1024 outside 5L. In fact the least-positive CRT choice produced by scanning these primes and avoiding their root differences is already L. The ratio at 13 is at most 1−9/13⁸; all other ratios up to 1024 are at most one. The logarithm of any positive correction from the remaining primes is at most 4/(3·1024³)<9/13⁸. Thus P_L<P². The sign can also be forced without that finite coincidence by choosing a multiple of L avoiding all short-prime root differences by CRT: at most seven residue classes are forbidden at any p≥13.

The comparison concerns primitive flags on two *specified neighboring lifts* in the same chart, not independence of arbitrary Pollock targets or a new coverage theorem.

```js
const L=23380940352n,B=1024;
const primes=[];for(let p=2;p<=B;p++)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
let h=0n,M=L, tested=0;
const norm=(x,p)=>(x%p+p)%p;
for(const p of primes){
 const P=BigInt(p);if((5n*L)%P===0n)continue;
 const R=Array.from({length:p},(_,v)=>v).filter(v=>norm(((750*v-450)*v+25)*v+24,p)===0);
 const bad=new Set(R.flatMap(v=>R.map(w=>norm(v-w,p))));
 for(let j=0;j<p;j++){
   const overlap=R.filter(v=>R.includes(norm(v-j,p))).length;
   if((overlap>0)!==bad.has(j))throw Error("difference");
   if(overlap&&j){
    const w=30n*BigInt(j),res=w**6n-468n*w**4n+54756n*w**2n+8214480n;
    if(res%P!==0n)throw Error("difference sextic "+p+" "+j);
   }
 }
 let k=0n;while(bad.has(Number((h+k*M)%P)))k++;
 h+=k*M;M*=P;tested++;
}
if(h!==L)throw Error("unexpected first CRT representative");
console.log({tested, digits:h.toString().length, hMod13:Number(h%13n)});
```
