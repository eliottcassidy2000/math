# Arithmetic coupling survives after both switches erase

This is a two-switch extension of the [one-switch singular-series calculation](https://github.com/eliottcassidy2000/math/commit/a4da26e47e4e3a635fdc72d1e897db3a80d0a468). Use the [span-54 safe cube](https://github.com/eliottcassidy2000/math/commit/687fb11b9ee9e7d04cf153e3f7f6cff29b7959e8), whose four gap tapes share their entire integer first-difference row. Name configurations ij using alternatives 6/10 and 36/40 respectively. With the 00 singular series normalized to 1, the four exact ratios are

    S00 = 1, S10 = 15/8, S01 = 9/8, S11 = 3/2.
   
In particular the arithmetic cross ratio S00*S11/(S10*S01) is **32/45**, not one. Every prime larger than 54 cancels since the offsets are then pairwise distinct. The only local nonunit cross ratios occur at 13 and 17: the omitted-residue counts in order 00,10,01,11 are (4,5,4,4) and (8,8,9,8), producing 4/5 and 8/9. Interestingly the prime 7 is the one where the entire union is inadmissible, but it contributes *no* coupling: its omitted-residue count is one in every sector.

The cross ratio cleanly separates joint arithmetic effects from the marginal one-switch rates. Conditional on the Hardy–Littlewood prime-tuple asymptotic, the same ratios apply to consecutive occurrences. Indeed each pattern has ten prime labels, and incidences with an extra intervening prime are bounded by finitely many eleven-label tuple counts, negligible compared with the ten-label asymptotic (inadmissible enlarged tuples have at most finitely many solutions). The exact rational singular-series ratios do not depend on that conjecture.

```js
const O=[];
for(const a of [36,40])for(const b of [6,10])
 O.push([0,4,b,12,16,22,30,a,46,54]);
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function ratio(i,j){
 let a=1n,b=1n;
 for(const p of P){a*=BigInt(p-new Set(O[i].map(x=>x%p)).size);b*=BigInt(p-new Set(O[j].map(x=>x%p)).size);}
 const d=gcd(a,b);return [a/d,b/d].join("/");
}
if(O.map((_,i)=>ratio(i,0)).join()!=="1/1,15/8,9/8,3/2")throw Error("coupling");
```
