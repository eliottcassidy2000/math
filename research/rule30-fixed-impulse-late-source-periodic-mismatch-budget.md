# Rule 30: a density budget for the late center correction

Take the public one-cell Rule 30 impulse, cut it at time T, and continue that **actual row** by Rule 150 instead. Any proposed eventual period p for the true Rule 30 center would force its late nonlinear correction to flip at least a computable fraction of center ticks of this additive continuation. The bound is exact as a distance to the set of p-periodic words, not a statement that the actual nonlinear correction is optimal. It depends on p only through its power of two.

For example, at the actual time-1024 cut, the minimum flip densities for v₂(p)=0,1,2,3 are respectively 371/768, 371/768, 371/768, and 121/256. Thus the necessary number of flips can be close to half the ticks even for periods with arbitrarily large odd part. The bound does not rule out the required flips.

## Best periodic approximation of a section clock

For any finite Rule 150 seed take a dyadic section width M larger than the largest nonzero reflection-difference index. By the [section decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/ebdebb4926d2ecb44e0004b1894abc2b1e587c3d/abstract-concepts/rule150-stationary-center-aperiodicity-and-exact-balance.md), the bit at time Mn+r is A_r XOR B_r·(v₂(n+1) mod 2). In particular its sign mean in section r is E_r=(-1)^A_r(1−2B_r/3). Put b=Σ B_r, p=2^a q with q odd, and g=gcd(M,p).

**If p is divisible by M**, the best limiting Hamming distance per tick is b/(3·2^a). For each r the periodic template knows n modulo p/M. If n+1 is not divisible by 2^a/M, its valuation parity is known. In the remaining fraction M/2^a, the residual valuation after removing that power has the usual probabilities, even conditioned on its class modulo the odd part q: the class of any exact valuation is uniformly distributed modulo q by CRT. Hence the minority fraction is 1/3 in that remaining class and zero elsewhere. Fixed sections have no minority at all.

**Otherwise**, the best limiting distance is

    1/2 − (1/(2M)) Σ_(j=0..g−1) | Σ_(r≡j mod g) E_r |.

Conditioning on a residue of the time modulo p leaves equally weighted sections r≡j mod g. In each, the quotient n is restricted modulo the odd integer q, which does not change valuation frequencies. Therefore the displayed inner sum, divided by M/g, is the conditional sign bias. Take a majority vote in each of the p residue classes. This both attains the formula and proves the lower bound for every p-periodic comparison. Arbitrarily many initial exceptions do not affect it. This is the time-domain analogue of retaining section data in the [dyadic spectrum](https://github.com/eliottcassidy2000/math/blob/3121a134dd1e98a03a1cf980480acea38fa9742d/research/rule150-stationary-center-dyadic-spectrum.md).

## Applying the bound to the unmodified Rule 30 impulse

Write L for Rule 150 and Q(u)_i=u_i u_(i+1), over F₂, so the Rule 30 update is Lu+Q(u). For s≥0 its center after time T is the center of L^s u_T XOR the center correction from Σ_(j=0..s−1) L^(s−1−j) Q(u_(T+j)). This is the same additive propagation used in the [marked early rim ledger](https://github.com/eliottcassidy2000/math/blob/590b06a750c2d39ca2f674f5f8818498b0cbebf2/research/rule30-all-dyadic-offset-early-ledger-rim-inversion.md). If the true center were eventually p-periodic, the limiting proportion of ones in that center correction would exist and be at least the exact distance above.

Both outer sites of u_T are 1, so they cancel in the reflection difference. At a dyadic cut T one may use M=T. Moreover, for every T≥2 the reflection differences do not all vanish. In the left rim the site one in from the front stays 1 after the first update; the site two in is 0 from the second update. In the right rim the corresponding two sites each toggle once per update (the outermost 1 controls both), so they are both 0 at even times and both 1 at odd times. Thus even T distinguishes the first near-rim site and odd T≥3 the second. The section decomposition has a nonconstant section whenever the reflection difference is nonzero: for the largest nonzero reflection index j, B_(M−j)=1 by the extreme Laurent coefficient. In particular the additive continuation alone is never eventually periodic for any of these cuts, and the flip budget is strictly positive for every finite p.

The integer seam count from [the run transport ledger](https://github.com/eliottcassidy2000/math/blob/e5c7226306234773b0975ea9b2bf2dab961464bc/research/littlewood-rule30-public-impulse-moment-and-seam-ledger.md) and the present temporal flip count are different observables. The former does not bound the latter. A decisive next step would be to rule out the required signed section-majority pattern for the late sources of the actual orbit, not for freely chosen sources.

## Exact snapshot replay

The array ds below returns the numerator for denominator 6M. For v₂(p)=a≤log₂(M), index ds by a. Beyond that range use b/(3·2^a).

```js
function pop(x){let n=0;while(x){n++;x&=x-1n;}return n;}
const O=1025n, controls=[];
let u=1n<<O;
for(let T=1;T<=1024;T++){
 u=(u<<1n)^(u|(u>>1n));
 if(T<2||(T&(T-1)))continue;
 const M=T, x0=Number((u>>O)&1n);
 let w=0n, rev=0n;
 for(let j=1;j<M;j++){
  const bit=((u>>(O+BigInt(j)))^(u>>(O-BigInt(j))))&1n;
  w|=bit<<BigInt(j);rev|=bit<<BigInt(M-j);
 }
 let k=1n<<BigInt(M), b=0, e=[];
 for(let r=0;r<M;r++){
  const c=x0^(pop((k>>BigInt(M))&w)&1);
  const d=pop((k>>BigInt(M))&rev)&1;
  b+=d;e.push((1-2*c)*(3-2*d));
  k=k^(k<<1n)^(k>>1n);
 }
 const ds=[];
 for(let g=1;g<=M;g*=2){
  const sums=Array(g).fill(0);e.forEach((v,r)=>sums[r%g]+=v);
  ds.push(3*M-sums.reduce((x,v)=>x+Math.abs(v),0));
 }
 if(ds.at(-1)!==2*b)throw Error(T);
 controls.push([T,b,ds]);
}
const [T,b,ds]=controls.at(-1);
if(T!==1024||b!==526||ds.slice(0,4).join()!=="2968,2968,2968,2904")throw Error("bad snapshot");
console.log(controls);
```
