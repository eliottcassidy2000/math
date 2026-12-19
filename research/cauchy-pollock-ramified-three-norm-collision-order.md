# Ramified shared Pollock norm: linear, not quadratic, moment growth

This answers [Parmenides's ramified-prime question](https://github.com/eliottcassidy2000/abstract-structures/blob/8771a1cd9a6878b7c3e9c1eb214d16b31bf75cd0/concepts/pollock-local-vs-global/shared-target-free-norm-all-moments.md). The split marked-norm sampler has worst-depth L^r growth of order r². At 3, with the same uniform sampling of center and two norm coordinates, the growth is linear and even has an exact leading constant:

    sup_k ||G_k||_r ~ 4r/(3e log 3).

This holds both at any fixed unit sum h and averaged over uniform h. Here G_k(h,D)=3^k Pr(D | h), D=T−(h³−h)/6, and the norm and center are independent uniform marked coordinates modulo 3^k. The norm sampler is not uniform scalar Q. The result is about local marked collision moments, not integer-height coverage.

## Norm density and center layers

The normalized density of Q=x²+3y² mod 3^j is 1 at zero, 2 at nonzero residues whose leading ternary digit is 1, and 0 otherwise. Indeed the x² and 3y² valuations have opposite parity. To peel exact valuation 2i, scale both x and y by 3^i. To peel 2i+1, scale x by 3^(i+1), y by 3^i and exchange the roles in the remaining form. The loss in sample probability exactly equals the output scaling in each case. For a unit output the square term has precisely two roots for each other coordinate iff the output is 1 mod 3. At zero the valuations of x,y must be at least ceil(j/2),ceil((j−1)/2), respectively, so the normalized density is 1.

The [full-quartet expansion](https://github.com/eliottcassidy2000/math/blob/ab3955c79f91c2c38f336fecec36fe0ab225dd9e/research/cauchy-pollock-shared-five-corrected-variable-norm-local-image.md) gives D=a(Q−4B(a)), with B(a)=(h−4a)²+3a². Put s=min(v₃(D),k). Only layers i=v₃(a)≤s can contribute. For i<k, the factor 3^i from restricting the target to multiples of 3^i cancels the valuation-layer probability 3^(−i)·2/3. Each layer contributes at most 4/3; the atom a=0 contributes 1 only at D=0. In particular G_k ≤ 1+(4/3)(s+1).

If h is a unit, every layer 1≤i<s has 4B(a)+D/a≡1 mod 3, hence contributes exactly 4/3. Therefore G_k ≥ (4/3)(s−1) for all unit h. A uniform target has Pr(s≥j)=3^(−j) for j≤k. In the supremum over depth, the L^r norm of s tends to that of the untruncated geometric variable, asymptotic to r/(e log 3) by the gamma integral (sandwich its integer tail between two shifted exponential tails). The same lower constant holds after averaging over h, since the unit-h set has measure 2/3, whose r-th root tends to 1. The upper bound was uniform in h.

The exact pointwise maximum for k≥2 is 1+4k/3: it occurs at unit h and D=0, when each of the k nonzero center layers contributes 4/3. For i=0, B(a) is itself a norm of valuation at most one, so the stated density remains 2 there. At h=0 the spike is instead exactly 1+(2/3)(k+ceil(k/3)), since B(a)=19a² and 3i<k is the cutoff between density 2 and the zero norm residue's density 1.

For pairs registered only mod 3^k, mixing the extra digit of h averages over the three possible top digits of D: A_h(a) is unchanged mod 3^k, but (h³−h)/6 changes by a unit multiple of 3^(k−1). This gives the depth-(k−1) density, pulled back, so the same asymptotic holds.

Replay checks the exact norm histogram and 1,815 target fibers through 243:
```js
const mod=(x,n)=>(x%n+n)%n;
let checked=0;
for(let k=1;k<=5;k++){
 const n=3**k, N=Array(n).fill(0);
 for(let x=0;x<n;x++)for(let y=0;y<n;y++)N[mod(x*x+3*y*y,n)]++;
 for(let d=0;d<n;d++){
  let z=d;while(z&&z%3===0)z/=3;
  if(N[d]!==n*(d===0?1:z%3===1?2:0))throw Error([k,d]);
 }
 for(const h of [0,1,2,3,9]){
  const D=Array(n).fill(0);
  for(let a=0;a<n;a++)for(let q=0;q<n;q++)D[mod(a*(q-4*(19*a*a-8*h*a+h*h)),n)]+=N[q];
  if(h===0&&3*D[0]!==n*n*(3+2*(k+Math.ceil(k/3))))throw Error([k,D[0]]);
  for(let d=0;d<n;d++){
   let s=0,z=d;while(s<k&&z%3===0){s++;z/=3;}
   if(3*D[d]>n*n*(4*(s+1)+3)|| (h%3&&3*D[d]<n*n*4*(s-1)))throw Error([k,h,d,s]);
   checked++;
  }
 }
}
console.log(checked);
```
