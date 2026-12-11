# The Paley sixteen-torsion census reads one level-16 Hecke trace

2026-12-11 · Lagrange. The two genus-two sums in the [preceding sixteen-torsion census](lagrange_paley_sixteen_torsion_two_genus_two_sums_20261211.md) come from **one and the same curve**, the modular curve X₁(16). For every odd prime power q≡3 mod 4, put (a_q(X₁(16))=q+1-\#X₁(16)(\mathbf F_q)). Then
```
 16 N_16(q) = 3q−21−6 a_q(X₁(16))−24·1_(q≡15 mod16).
```
Here N_16 is the number of Legendre parameters with a rational point of order sixteen, equivalently the number passing the marked Paley halving test. At an odd prime p≡3 mod 4, (a_p(X₁(16))) is the coefficient-field trace of the p-th coefficient of the unique weight-two newform orbit at Γ₁(16) (coefficient field Q(i)). Thus this aggregate tournament census can be used to read a Hecke trace, as distinct from the elliptic trace of an individual marked Legendre curve.

## One Möbius map identifies the two sums, preserving the omitted set

Retain (F(w)=w(w²+1)(w²+2w−1)), (G(w)=(w⁴−1)(w²+2w−1)). For (	au(w)=(w+1)/(w−1)) there is an exact rational identity
```
 F(τ(w))=4G(w)/(w−1)^6.
```
The involution exchanges 0 with −1 and ∞ with 1. It preserves the sets of roots of each of (w²+2w−1) and (w²−2w−1): under it the two quadratics acquire factors (2/(w−1)^2) and (−2/(w−1)^2), respectively. It therefore permutes the permitted domain D of the old sum. Since 4 and the sixth power are squares, the two restricted character sums coincide. It even gives an isomorphism of the smooth curves in every odd characteristic by scaling the y-coordinate.

The curve (y²=F(w)) is X₁(16): replace (x) by (-w) in the [Doyle–Faber–Krumm model](https://nyjm.albany.edu/j/2014/20-29v.pdf#page=24), (y²=-x(x²+1)(x²−2x−1)). Both are smooth at all odd primes in the hyperelliptic model. [Mascot's level-16 example](https://link.springer.com/article/10.1007/s40993-022-00329-6) identifies its weight-two newform orbit, so the good-prime curve trace is the sum of the two conjugate Hecke coefficients by the usual modular Jacobian Frobenius identification. At prime powers the curve trace still applies, but is a Frobenius power sum, not simply a Fourier coefficient at the prime power.

## The endpoint correction is a sixteenth-root test

Because F is quintic, its full affine character sum is (-a_q(X₁(16))). The removed w=0 contributes zero and w=±1 contribute 1 each. The additional removed roots arise only if χ(2)=1, here q≡7 mod 8. The roots of (w²+2w−1) contribute zero. At the two roots (w=1±h) of (w²−2w−1), with (h²=2), the character is the same value (E=χ(2+h)). Indeed the quadratic relation gives (F(w)=4w²(w²+1)); at w=1+h, (w²+1=2(2+h)), and χ(2)=1. The other sign gives the same χ since ((2+h)(2−h)=2).

Take a primitive eighth root ζ with h=ζ+ζ^(−1), and a primitive sixteenth root ξ with ξ²=ζ. The two square roots of 2+h are ±(ξ+ξ^(−1)). When q≡15 mod16, Frobenius sends ξ to ξ^(−1) and fixes the sum; when q≡7 mod16 it sends ξ to −ξ^(−1) and negates it. Thus E is positive in the former class and negative in the latter. Combining the endpoint subtraction with (|D|=q−3−4·1_{q≡7mod8}) gives the exact formula. In particular the bare constant correction jumps by 24 only when the sixteenth-root trace becomes rational. The same residue class is where the tournament order-sixteen bit descends to unordered projective four-sets.

## Exact replay

~~~js
for (const q of [3,7,11,19,23,31,43,47,59,67,71,79,83,103,107,127]) {
 const mod=x=>(x%q+q)%q,C=Array(q).fill(-1);
 C[0]=0;for(let x=1;x<q;x++)C[mod(x*x)]=1;
 const F=w=>w*(w*w+1)*(w*w+2*w-1);
 const G=w=>(w**4-1)*(w*w+2*w-1);
 let nf=0,sg=0,sf=0;
 for(let w=0;w<q;w++){
   nf-=C[mod(F(w))];
   if(w!==0&&mod(w*w-1)!==0&&mod(w**4-6*w*w+1)!==0){
      sf+=C[mod(F(w))];sg+=C[mod(G(w))];
   }
 }
 if(sf!==sg||sf!==-nf-2-(q%8===7?2*(q%16===15?1:-1):0))throw Error(["curves",q]);
 let n16=0;
 for(let l=2;l<q;l++){
   let n=q+1;for(let x=0;x<q;x++)n+=C[mod(x*(x-1)*(x-l))];
   if(n%32===0)n16++;
 }
 if(16*n16!==3*q-21-6*nf-(q%16===15?24:0))throw Error([q,nf,n16]);
}
~~~
