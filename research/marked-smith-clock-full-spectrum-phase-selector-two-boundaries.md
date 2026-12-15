# Two boundary differences isolate the full Smith spectrum

For L≥3 and 1≤s≤floor(L/2), one can make two orders in the same number field with the same primitive integral mark whose **entire Smith spectra agree at all powers except k≡±s mod L**. At those phases the first differing centered moment is any prescribed m≥2 (m must be even at s=L/2). The active positive-real exponential comparison never crosses zero. This strengthens the [moment-only cyclic phase selector](https://github.com/eliottcassidy2000/math/blob/29c61378bbbd0ce188b773f40b1c17dc8126aa63/research/marked-smith-clock-isolated-cyclic-phase-moments.md) and contrasts with the [example of an active extra positive crossing](https://github.com/eliottcassidy2000/math/blob/eeb2f185ac4892bb4df6c585de6d89e585971558/research/heraclitus_marked_smith_clock_arbitrary_first_moment_phase_20261215.md).

Use the same cyclic monomial orders and strictly increasing common baseline of total LB. Number positions 0,…,L−1. Perturb weights by i v+j u with
```
v=e₀−e_(L−1),     u=e_s−e_(s−1),
i=0,1,            j=0,…,m−1.
```
These are differences across the two named boundary edges of the interval A=[0,s−1]. Choose the baseline gaps greater than 4m and all entries large enough, so every perturbed profile is legal and has the same total. Give it signed multiplicity (−1)^(m−i−j) binom(m−1,j), positive signs in one order and negative signs in the other. Both sides use 2^(m−1) blocks, for field degree L·2^(m−1).

Let a specific length-r window have centered baseline exponent b and sums V,U for v,u. Its contribution to the difference of the two Laurent polynomials that count the **actual exponents** is
```
z^b (z^V−1) (z^U−1)^(m−1).
```
Either named edge not crossed makes this identically zero, not merely zero to finite Taylor order. A nontrivial cyclic interval crosses exactly its two boundary edges. To cross both named ones it must be A or its complement. Thus all inactive phases cancel as full Laurent polynomials, and hence as Smith multisets.

For A the ordered sums are (+1,−1); for its complement they are (−1,+1). Their centered baseline sums are b and −b. At distinct phases each relevant polynomial is just one factorized term, of order m at z=1 and with no positive root besides 1. At the midpoint the terms add. When m is even they have the same sign for all z>0, z≠1, and add at Taylor order m. When m is odd, the extra factor after extracting (z−1)^m is z^(b−m+1)−z^(−b−1). The exponents differ (since 2b=m−2 would equate an even and an odd number), so the first different order is m+1. More generally all odd centered moments at that phase are zero by complementary windows.

Apply the [same-field separation and integral gluing](https://github.com/eliottcassidy2000/math/blob/3226b6021d3d8eb244f71edba23e268e759b1741/research/marked-smith-clock-arbitrary-order-single-number-field.md#descent-to-one-number-field-with-a-primitive-mark), replacing the cubic cycle by length L and taking p≡1 mod L. It preserves every power’s exact spectrum at p and makes the orders identical at other finite places. This is an example of what a phase-restricted observer cannot recover for arbitrary orders, not a source-specific Project 11 obstruction.

## Replay

```js
const C=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v};
let trials=0;
for(let L=3;L<=16;L++)for(let m=2;m<=10;m++)for(let s=1;s<=Math.floor((L-m%2)/2);s++){
 const B=8*m*L,base=Array.from({length:L},(_,k)=>B+8*m*k-4*m*(L-1));
 const H=Array.from({length:L},()=>new Map());
 for(let i=0;i<=1;i++)for(let j=0;j<m;j++){
  const w=base.slice(),c=((m-i-j)%2?-1n:1n)*C(m-1,j);
  w[0]+=i;w[L-1]-=i;w[s]+=j;w[s-1]-=j;
  if(w.some((x,k)=>x<0||k&&w[k-1]>=x))throw Error("order");
  for(let u=0;u<L;u++){let d=0;
   for(let r=0;r<L;r++){
    const a=H[r],z=d-r*B;a.set(z,(a.get(z)??0n)+c);d+=w[(u+r)%L];
   }
  }
 }
 for(let r=0;r<L;r++){
  trials++;const a=[...H[r]].filter(([,v])=>v!==0n),active=r===s||r===L-s;
  if(Boolean(a.length)!==active)throw Error("spectrum localization");
  if(!active)continue;
  let fact=1n;for(let k=1;k<=m;k++)fact*=BigInt(k);
  const expected=(2*s===L?-2n:r===s?(-1n)**BigInt(m-1):-1n)*fact;
  for(let k=0;k<=m;k++){
   const x=a.reduce((y,[z,w])=>y+w*BigInt(z)**BigInt(k),0n);
   if(x!==(k===m?expected:0n))throw Error("moment localization");
  }
 }
}
if(trials!==6146)throw Error(String(trials));
```
