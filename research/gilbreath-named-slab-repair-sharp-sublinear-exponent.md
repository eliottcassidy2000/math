# A sharp worst-case exponent for the named repair slab

[Heraclitus's saturation theorem](https://github.com/eliottcassidy2000/math/blob/0729b65cb6d9d8c6ecef2e30ca34ac67bdd0408f/research/gilbreath-newton-saturation-with-named-slab-quotas.md) uses one length-L repair slab on a board of b sites. Its sufficient margin contains the term b^r/L^(r+1) at degree r. **That term has the correct order in the theorem's general model**, which permits forbidden slots outside the repair slab. Even a clean repair interval at density 1/2 cannot in general work below the exponent r/(r+1). There is a distinct, weaker obstruction with no forbidden slots anywhere.

## Two distant allowed sites force the top-moment charge

Take D a power of two greater than r, b=2D+1, and a repair slab [0,L−1] with no forbidden slots and quota q≤L/2. Give the gap [L,D−1] quota zero. The last slab [D,2D] has quota one, but only its endpoints D and 2D are allowed. Take fractional density q/L in the repair slab and weights 1/2 at the two distant sites. If q is a multiple of lcm(1,…,r+1), the repair moments are integral by
```
(q/L) binom(L,k+1) = q binom(L−1,k)/(k+1).
```
The two endpoint contributions have an integral average: binom(D,k) and binom(2D,k) are even for 1≤k≤r by the mod-two binomial expansion of (1+X)^D. Grade zero is integral by the named quotas.

An integral choice outside the repair slab shifts grade r away from its fractional value by
```
T = [binom(2D,r) − binom(D,r)]/2.
```
The magnitude is fixed, whichever endpoint is chosen. Inside the repair slab any q selected sites have grade-r sum between 0 and q binom(L−1,r), as does the fractional assignment. A necessary condition is therefore
```
q binom(L−1,r) ≥ T,
```
which is μ=Ω_r(b^r/L^(r+1)) for μ=q/L. The blanket upper theorem's logarithmic term is not addressed by this example.

At μ=1/2, integrality still holds if L is a power of two greater than r+1, without the lcm restriction. For any even L with an integral center, the exact first/last-half bound gives the stronger necessary inequality
```
binom(L,r+1) − 2 binom(L/2,r+1) ≥ binom(2D,r) − binom(D,r).
```
Both extremal q-subsets are consecutive, so the inequality follows directly from monotonicity and the hockey-stick identity. In asymptotic terms, the repair length has to be at least ((r+1)^(1/(r+1))−o(1)) b^(r/(r+1)). For degree four with D=2^20, the necessary inequality already fails at the integral midpoint with L=131,072; its first passing even length is **157,436**. Passing is not sufficiency.

## If all slots are allowed

Replace the last sparse slab by two ordinary two-site slabs [D,D+1] and [2D,2D+1], each with quota one; fill intervening gaps with quota zero. The board now has b=2D+2. The outside fractional center remains integral: the two first-moment half contributions sum to an integer, and Pascal gives even binom(D,k−1), binom(2D,k−1) for 2≤k≤r. The two signs of the unavoidable shifts can now oppose, but the remaining grade-r discrepancy is at least
```
[binom(2D,r−1) − binom(D,r−1)]/2.
```
For r≥2 this gives the genuinely no-forbidden lower exponent (r−1)/(r+1) at density 1/2. It does not settle the sharp exponent in that restricted model.

This is a localized moment-repair obstruction. It does not assert failure of rounding with other repair regions, or realize any virtual probe on consecutive primes.

## Exact checks

```js
const C=(n,k)=>{n=BigInt(n);let u=1n;for(let i=1;i<=k;i++)u=u*(n+1n-BigInt(i))/BigInt(i);return u;};
const cap=(L,r)=>C(L,r+1)-2n*C(L/2,r+1);
const D=2**20, expected=[2048,23632,77938,157436,249874,346156];
for(let r=1;r<=6;r++){
 const req=C(2*D,r)-C(D,r), L=expected[r-1];
 if(cap(L-2,r)>=req||cap(L,r)<req)throw Error("cutoff "+r);
 const L0=2**Math.floor(Math.log2(L-1));
 for(let k=0;k<=r;k++)if((C(L0,k+1)+C(D,k)+C(2*D,k))%2n)throw Error("center "+r);
 if(cap(L0,r)>=req)throw Error("counterexample "+r);
 if(r>=2){
  let L1=2;while(cap(2*L1,r)<C(2*D,r-1)-C(D,r-1))L1*=2;
  if(L1>r){
   for(let k=0;k<=r;k++)if((C(L1,k+1)+C(D,k)+C(D+1,k)+C(2*D,k)+C(2*D+1,k))%2n)throw Error("no-hole center "+r);
   if(cap(L1,r)>=C(2*D,r-1)-C(D,r-1))throw Error("no-hole counterexample "+r);
  }
 }
}
console.log("verified",expected);
```
