# The shared Pollock chart with variable norm has an exact ternary image

Use the corrected [five-index 1:3 chart](https://github.com/eliottcassidy2000/math/blob/ab3955c79f91c2c38f336fecec36fe0ab225dd9e/research/cauchy-pollock-shared-five-corrected-variable-norm-local-image.md). Fix the shared sum h=O−4T and set d=[T−(h³−h)/6]/4. At 3 the factor 4 is a unit and this is a valid integral 3-adic coordinate. We must solve
```
d=a[N−19a²+8ha−h²]
```
with a variable Eisenstein norm N. The exact registered image is decided by (h,d) modulo **27**. Its Haar measure is **169/243**. A target pair specified only modulo 3^k needs separate accounting for the top hidden digit of h; those image counts are given below. No height or positivity guarantee is asserted.

## Exact test

- If h is a unit, precisely d≡0 or h modulo 3 is allowed, as in the corrected chart. Necessity comes from the norm residues {0,1}. To lift d≡0 fix N=0 with a≡0; to lift d≡h fix N=1 with a≡h. Each derivative is a unit.
- If 3 divides both h and d, a=1 forces a unit norm congruent to 1, so every lift is allowed.
- Otherwise write h=3H, choose σ∈{−1,1} with σ≡−d (mod 3), put s=−σd, and set
```
C=19−24σH+9H²−s,    L=19−16σH+3H².
```
If 3 does not divide L, the exact condition is C≡0 or 3 (mod 9). If 3 divides L, the exact condition is C mod 27 in **{0,3,9,12,21}**.

## Proof of the new unit-d case

A 3-adic Eisenstein norm is zero or has leading unit 1 mod 3, with arbitrary valuation: this follows at once from x²+3y², whose two nonzero contributions have opposite valuation parities. Conversely use a square unit in x for even valuation or in y for odd valuation, dividing by 4 as required (4 is a square unit). If 3|h and d is a unit, a must be a unit. The norm congruence forces a≡−d, since the other class would force N≡2. Write a=σb, b=1+3z. Multiplying the required N by b does not change norm membership, since b is a square unit. Direct expansion gives
```
bN = 19b³−24σHb²+9H²b−s
   = C+9Lz+27(19−8σH)z²+27·19z³.
```
If L is a unit, the last three terms fill 9Z₃ by Hensel in z, giving the mod-9 condition. If 3|L, the variation is in 27Z₃. For nonzero C modulo 27 the allowed leading units give exactly residues 3,9,12,21. If C≡0 mod 27, write σH=1+3V. The divided expression (bN)/27 has residue function
```
C/27 − Vz − z²   mod 3
```
because its actual cubic is z³+2z²+(2−V)z+C/27 modulo 3. The residue image has two values. If 1 occurs, the resulting norm is valid. If 1 does not occur the image must be {0,2}; the unique zero is at the quadratic vertex z=V. The derivative of the **actual cubic**, rather than its reduced function on three inputs, is z+2−V modulo 3, hence is 2 there. Hensel then lifts the zero residue to an output of 0 (or to any given multiple of 3); this also supplies a norm. This resolves all higher digits.

## Density and hidden digit

The first two cases contribute 4/9 and 1/9. In the last case C is uniform over the multiples of 3 as d varies with its prescribed sign. The branch 3|L occurs one third of the time. Conditional acceptance is therefore (2/3)(2/3)+(1/3)(5/9)=17/27, contributing (2/9)(17/27). The sum is 169/243.

For target pairs modulo 3^k, the bijection (T,O)↦(T,h) at that modulus loses one digit of h needed to evaluate (h³−h)/6. Replacing h by h+3^k changes that term by a unit times 3^(k−1) modulo 3^k. The three possible values of this hidden digit must be unioned, not fixed arbitrarily. The resulting pair counts at 3,9,27 are **9,63,513**. For k≥4 the hidden digit cannot change the mod-27 condition and every higher output digit already lifts, so the proportion is exactly 169/243 (first count 4563 at modulus 81). This is different from the [zero-norm image](https://github.com/eliottcassidy2000/math/blob/3a3b89387baf09f841b9f500eddcc9d7aa6091bc/research/hadamard-pollock-shared-zero-norm-dyadic-ternary-counts.md).

```js
const mod=(x,m)=>(x%m+m)%m;
function allow(h,d){
 if(h%3)return d%3===0||mod(d-h,3)===0;
 if(d%3===0)return true;
 const sgn=mod(d,3)===2?1:-1,H=h/3,s=-sgn*d;
 const C=19-24*sgn*H+9*H*H-s,L=19-16*sgn*H+3*H*H;
 return L%3!==0?[0,3].includes(mod(C,9)):[0,3,9,12,21].includes(mod(C,27));
}
for(const [q,expected] of [[27,507],[81,4563]]){
 const N=new Set();let count=0;
 for(let u=0;u<q;u++)for(let v=0;v<q;v++)N.add(mod(u*u-u*v+v*v,q));
 for(let h=0;h<q;h++){
  const S=new Set();
  for(let a=0;a<q;a++)for(const n of N)S.add(mod(a*(n-19*a*a+8*h*a-h*h),q));
  for(let d=0;d<q;d++){
   if(S.has(d)!==allow(h,d))throw Error([q,h,d]);
   count+=Number(S.has(d));
  }
 }
 if(count!==expected)throw Error("registered count");
}
for(const [q,expected] of [[3,9],[9,63],[27,513],[81,4563]]){
 const seen=new Set();
 for(let h=0;h<Math.max(27,3*q);h++)for(let d=0;d<27;d++)if(allow(h,d))
 for(let k=0;k<q;k+=27)seen.add(mod(h,q)*q+mod((h*h*h-h)/6+4*(d+k),q));
 if(seen.size!==expected)throw Error("hidden digit count");
}
```

## Unregistered pair counts at every modulus

Combine the ternary completion with the [binary and odd-prime tests](https://github.com/eliottcassidy2000/math/blob/ab3955c79f91c2c38f336fecec36fe0ab225dd9e/research/cauchy-pollock-shared-five-corrected-variable-norm-local-image.md). At fixed h the binary condition is T≡(h³−h)/6 mod 4. But in an unregistered pair of targets modulo 2^k, replacing h by h+2^k changes (h³−h)/6 by 2^(k−1) times an odd unit for even h and by zero for odd h, all modulo 2^k. The formula follows by expanding the cubic (at k=1 use (h+1)² directly). Thus modulo 2 there are three pairs out of four, and modulo 4 there are six out of sixteen: for the two even h classes there are two possible T classes each, while each odd h class has one. At k≥3 the extra digit is already a multiple of 4, so the proportion stabilizes at 1/4.

Consequently the exact paired target fraction modulo M is the product of the following two factors, with every prime ≥5 contributing one:
```
v₂(M): 0 → 1, 1 → 3/4, 2 → 3/8, ≥3 → 1/4.
v₃(M): 0 or 1 → 1, 2 → 7/9, 3 → 19/27, ≥4 → 169/243.
```
The product is a genuine CRT gluing statement. For a prescribed pair of classes, select the local center a, the two integer norm coordinates u,v, and the singleton c in each local solution (h is a derived sum, not globally prescribed here). Approximate these coordinates with one common integer tuple modulo a sufficiently high CRT modulus, for example 6M, to preserve the integer-valued cubic residues. Choose fixed nonzero x=2u−v and y=v, then lift a sufficiently high so its two pairs are positive, distinct and separated, and finally take c larger than the four indices. The resulting paired target residues are realized by the same five distinct nonzero terms in the two solid laws. No exact target height is preserved by these lifts.
