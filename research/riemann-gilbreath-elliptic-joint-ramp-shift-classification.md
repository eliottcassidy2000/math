# Exact shift criterion for the joint ramp nonsquare test

Generalize [Shannon's joint-ramp start](https://github.com/eliottcassidy2000/math/blob/b8b539c576bca7f39d38ee44676fc87d7772d331/research/shannon-gilbreath-elliptic-trace-joint-ramp-phase.md). For any even signed shift s in full-gap units, the robust test is that X, 10−X and X+4s are simultaneously nonzero nonsquares modulo each odd prime. The exact all-prime criterion is:
1. Pass that explicit test at 3,5,7,11,13,17,19,23.
2. No prime congruent to 3 modulo 4 divides 2s+5.

Indeed, if the three roots are distinct modulo a prime, the same cubic character expansion and Hasse bound as in the cited note give a positive count for p≥29 (the leading coefficients and R≤12 are unchanged). At p≥29 dividing s, the first and third tests coincide, and the two-nonsquare count for sum 10 is positive. At p≥29 dividing 2s+5, the second and third arguments are negatives of one another. Thus the test is impossible when p≡3 mod 4, and reduces to the same positive two-nonsquare test when p≡1 mod 4. An inert divisor below 29 is already rejected by the explicit tests. These exhaust root collisions, since p dividing 10 is included in the small bank.

The least nonzero even absolute shift is **24**, and only +24 works at that magnitude. For positive shifts 2,4,…,22, the smallest rejecting primes are 3,3,7,3,3,5,3,3,5,3,3. For negative shifts −2,−4,…,−24 they are 3,3,7,3,3,5,3,3,5,3,3,7. These are direct finite checks; +24 passes the small bank and 2·24+5=53. The next positive example is +30, where 2·30+5=65=5·13 and the small bank passes.

There are infinitely many positive passing shifts without a prime-distribution assumption. Choose odd j congruent to 1 modulo all the multiplicative orders of 53 modulo 3,5,7,11,13,17,19,23, and set 2s+5=53^j. Since 53≡1 mod 4, s is even; its residue at every small test prime is the same as for 24. The only prime divisor of 2s+5 is 53. Each admissible shift can therefore be used in Shannon's joint-start CRT with sufficiently divisible cap. This classifies the robust phase test with the cap divisible by the wheel, not every way finite truncations might avoid prime factors and not any consecutive-prime realization.

```js
function ok(p,s){const square=new Set(Array.from({length:p},(_,i)=>i*i%p));
 return Array.from({length:p},(_,i)=>i).some(x=>[x,10-x,x+4*s].every(y=>!square.has((y%p+p)%p)));}
const bank=[3,5,7,11,13,17,19,23];
if([24,30].some(s=>bank.some(p=>!ok(p,s))))throw Error("positive");
for(let s=-24;s<24;s+=2)if(s && bank.every(p=>ok(p,s)))throw Error("minimal");
```
