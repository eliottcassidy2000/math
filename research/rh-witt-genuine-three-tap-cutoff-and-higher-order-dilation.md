# First genuine three-tap Witt interaction, and an exact higher-order scaling law

In the [independent Witt factor model](https://github.com/eliottcassidy2000/math/blob/c1ff28032ceac471de05d499660acc1bcb558710/research/rh-witt-shared-rail-sharp-first-carry-interaction.md), a factor at index i is 1−a_i t^i with a_i in p^(k−tau_i) Z/p^k, where tau_i=min(k,v_p(i)). The [closed rail count](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md) prices fully independent direct taps. Between that model and full coefficient conversion, one can precompute every pair correction but no triple correction. We determine the exact degree cutoff of that intermediate model.

For d≥2, define T_d(p,k) as the smallest sum of d distinct positive indices with sum of their truncated valuations at least (d−1)k+1. This is exactly the first degree at which a genuine d-way term can survive. The product of d eligible coefficients has minimum valuation dk−sum tau_i. Sharpness does not require separating other subsets having the same index sum: restrict to the named d taps and alternate their on/off choices (the full Boolean mixed difference). Lower-order terms disappear, leaving only the pure product, nonzero for the smallest allowed powers of p. Before the cutoff there is no correction of order ≥d: any nonzero higher product has every d-factor subproduct nonzero, and its total index sum is larger. Thus the first triple also marks the precise end of validity for wiring that precomputes only singleton and pair terms, regardless of any incidental collisions of subset sums.

## Three taps: explicit for every prime and precision

Write 2k+1=3q+r with 0≤r≤2. For p≥5 the exact cutoff is

| r | Cutoff | Valuation triple |
|---|---:|---|
| 0 | 6p^q | (q,q,q) |
| 1 | (p+3)p^q | (q,q,q+1) |
| 2 | (3p+1)p^q | (q,q+1,q+1) |

An equal-valuation pair uses multiples 1,2 of its power; a triple uses 1,2,3. To prove the table, compare the largest valuation c. For r>0, c≥q+2 is already more expensive than the listed bound; c≤q is infeasible. At c=q+1 the other two must sum to at least 2q+r−1. For r=2 the only possibilities are (q,q+1) and (q+1,q+1). For r=1 they are (q,q), (q−1,q+1), (q,q+1), and (q+1,q+1); each of the last three is strictly more expensive. For r=0, c≤q forces all q. If c=q+1, at least one other valuation is ≥q (else the total is below 3q), and these two taps cost at least (p+1)p^q before paying the third. If c≥q+2 the largest tap alone exceeds the bound. This handles truncated top shells too.

For p=2 or 3 use the following nine starting values, in order k=1,…,9, then T_3(p,k)=p² T_3(p,k−3) for all k≥10:

    p=2:  12,14,24,28,52,88,112,208,352
    p=3:  18,30,54,117,270,486,1053,2430,4374

The start values are exact finite enumeration of valuation triples. At a level a<k, j distinct taps of that exact valuation have minimum sum p^a times the sum of the first j positive integers coprime to p. At the capped level k, use the first j positive integers without any restriction. This proves the enumeration exhausts the minimum. At k=3 the dyadic first triple is indices 4,8,12, and the first ternary triple is 9,18,27. One interacting pair does not force these three-way thresholds. For k=2 the first pair at p²+p is below the first triple at 3p²+p for odd p.

## Every order is eventually exactly periodic up to dilation

Put C_d=d(d+1)/2 and A=ceil(((d−1)k+1)/d). If k>d and C_d p^A<p^k, then

    T_d(p,k)=p^(d−1) T_d(p,k−d).

The test applies for all sufficiently large k for each fixed p,d because k−A tends to infinity. To prove it, the first d multiples of p^A give a witness of total size C_d p^A; no minimizing index can therefore have valuation ≥k. If any valuation were ≤d−1, even putting every other valuation at k−1 would give total at most (d−1)k, a contradiction. Divide all minimizing indices by p^(d−1). Each resulting valuation is positive and ≤k−d, and their sum decreases by exactly d(d−1); hence the new tuple works at precision k−d. In the other direction, multiply a minimum tuple at k−d by p^(d−1). Truncated valuations are then at least the old truncated values plus d−1, so the lifted tuple works. For d=3 and k≥10, k−A≥3 and 6<p³, giving the claimed recurrence.

This gives an exact digit-dilation law for independent finite Euler taps. It does not estimate arithmetic tensor height or RH. The recurring distinction between studying only pairs and retaining a genuine higher-order mark is also present in the [named partner in the Paley nine-clock](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/research/paley-nine-mixed-excursion-exact-partner-return.md): that is a comparison of what a projection forgets, not an identification of the two clocks.

## Triple cutoff replay

```javascript
const cutoff=(p,k)=>{
  let best=null;
  for(let a=1;a<=k;a++)for(let b=a;b<=k;b++)for(let c=b;c<=k;c++){
    if(a+b+c<2*k+1)continue;
    let s=0n, i=0, last=0;
    for(const v of [a,b,c]){
      if(v!==last){i=0;last=v;}
      do {i++;} while(v<k && i%p===0);
      s+=BigInt(i)*BigInt(p)**BigInt(v);
    }
    if(best===null||s<best)best=s;
  }
  return best;
};
const table=[[12,14,24,28,52,88,112,208,352],[18,30,54,117,270,486,1053,2430,4374]];
for(const p of [2,3,5,7,11,17,101])for(let k=1;k<=32;k++){
  let expected;
  if(p<5) expected=k<=9?BigInt(table[p-2][k-1]):BigInt(p*p)*cutoff(p,k-3);
  else expected=BigInt([6,p+3,3*p+1][(2*k+1)%3])*BigInt(p)**BigInt(Math.floor((2*k+1)/3));
  if(cutoff(p,k)!==expected)throw Error([p,k]);
}
```
