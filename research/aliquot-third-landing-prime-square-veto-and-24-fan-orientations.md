# A prime-square veto for third aliquot landings

The [cross-driver fan](https://github.com/eliottcassidy2000/math/blob/34c5f4ffc77d417fa4f50d8a5cf8fcd1f4ff0c8a/research/aliquot-cross-driver-common-fans-and-repunit-guard.md) with prime-pair sum S has common outputs 1 and S+1. A later common output requires one repunit R in every driver base. The [three-digit exclusion](https://github.com/eliottcassidy2000/math/blob/35a71869e27ad06e93b1ffca199e7c27b9cb638e/research/aliquot-cross-driver-no-three-digit-landing.md) bounded the first conceivable third landing. In the canonical sum-24 fan we can now **rule it out at every height**.

## Keep the next digit at each driver prime

If R=R_p(e)=R_q(f), where p and q are distinct odd primes and e,f≥2, the native q-word gives R≡1+q mod q². On the p-word write R−1=p R_p(e−1), so the exact next-digit test is
```
p R_p(e−1) ≡ q (mod q²).
```
It is stronger than merely saying that the q-valued address is nonzero. If p≠1 mod q and d is its multiplicative order at q, even the reduced test forces d|(e−1). If p^d≡1 mod q², every such p-word gives R≡1 mod q², so these two driver primes cannot share a repunit of length ≥2 in both bases. This does not require any bound on e or f. In particular 7 has order four mod 5 but 7^4=2401≡1 mod 25. Thus the drivers **5 and 7 cannot share a third aliquot target**, and the canonical {5,7,11} fan at 1 and 25 stops there.

There is also a genuinely three-driver veto. In {5,11,17}, reduction at 11 forces e_17−1 divisible by 10 (the order of 17 mod 11). At 5, the order of 17 is four, so e_17−1 must be divisible by 4 as well. Then 17^(e_17−1)≡1 mod 25 by Euler's theorem; 17−1 is invertible mod 25. This is incompatible with the native base-five next digit. Neither of the two comparisons alone gives that particular obstruction.

## All eight orientations of the same three prime pairs

Choose one driver from each of {5,19}, {7,17}, {11,13}. The next digit rules out six orientations. The survivors of this *local test*, with the exact necessary classes for m=e−1, are:
```
drivers 5,13,17:    m_5 ≡ 1216 mod 3536
                   m_13 ≡ 208  mod 340
                   m_17 ≡ 768  mod 780
drivers 11,17,19:   m_11 ≡ 3936 mod 15504
                   m_17 ≡ 17010 mod 18810
                   m_19 ≡ 240  mod 7480
```
In these two remaining orientations respectively, the base-17 length alone puts a third output at or above 1+24 R_17(769) and 1+24 R_17(17011), of **947** and **20,932** decimal digits. These are necessary lower bounds, not attained outputs. The other six orientations are excluded without a height bound. Pairwise congruence compatibility of the remaining exponents still does not give an equal integer landing.

## Exact replay

For fixed p and foreign q, iterate r→pr+1 mod q² from zero to its first return. Because p is a unit, this is a period for the entire repunit row. Combine the two periods for the two foreign primes and retain only lengths with the required next digit at both.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
function check(B){
 return B.map(p=>{
  const qs=B.filter(q=>q!==p);
  const period=qs.map(q=>{let r=0,d=0;do{r=(p*r+1)%(q*q);d++;}while(r);return d;}).reduce(lcm,1);
  let residues=[0,0],ok=[];
  for(let m=1;m<=period;m++){
   for(let j=0;j<2;j++)residues[j]=(p*residues[j]+1)%(qs[j]**2);
   if(qs.every((q,j)=>p*residues[j]%(q*q)===q))ok.push(m%period);
  }
  return [period,ok];
 });
}
let survivors=[];
for(const a of [5,19])for(const b of [7,17])for(const c of [11,13]){
 const B=[a,b,c].sort((a,b)=>a-b),out=check(B);
 if(out.every(([period,ok])=>ok.length))survivors.push([B,out]);
}
if(JSON.stringify(survivors)!==JSON.stringify([
 [[5,13,17],[[3536,[1216]],[340,[208]],[780,[768]]]],
 [[11,17,19],[[15504,[3936]],[18810,[17010]],[7480,[240]]]]
]))throw survivors;
const target=e=>1n+24n*(17n**BigInt(e)-1n)/16n;
if(String(target(769)).length!==947||String(target(17011)).length!==20932)throw "digits";
```

This is the aliquot analogue of keeping a prime-power clock in a Collatz receipt: reducing 25 down to 5 erases exactly the digit that vetoes the canonical fan. It does not prove that all odd-prime fans lack a third target.
