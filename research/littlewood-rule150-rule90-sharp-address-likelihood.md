# Sharp Rule 150 / Rule 90 address likelihood bounds

The Rule 90 singleton population measure has independent binary digits with P(1)=2/3. The nonperiodic last-born Rule 150 [report measure](https://github.com/eliottcassidy2000/math/blob/ace7fc6ed58c33ca6a36b63ff7dcfc0a5200d1df/research/littlewood-rule150-report-renewal-and-dimension.md) has all the same finite addresses but different weights. For every binary word w of length n, let R(w) be its Rule 150 cylinder mass divided by its Rule 90 cylinder mass. Put x=3/(1+√5). The exact range endpoints are

    min R(w) = x^n,                           attained at 0^n;
    max R(w) = x^n (3/2)^(n/2),                n even, at (10)^(n/2);
    max R(w) = x^n (3/2)^((n−1)/2) √5/2,       n odd,  at (10)^((n−1)/2)1.

Each extremizer is unique for its stated length. These are comparisons of public spatial-population time measures, not recovery or prediction of a stationary column.

## Why the alternating prefix wins

Factor w uniquely into complete runs 1^k0 followed by 1^j. After removing the universal factor x^n, each complete run contributes a_k=(4−(−1/2)^k)/3, and the unfinished run contributes

    b_j = A + B(−1/2)^j,
    A=4/[3(λ−2)],    B=−1/[3(λ+1)],    λ=1+√5.

This follows by dividing the Rule 150 renewal mass p_k and tail mass Σ_(k≥j)p_k by the corresponding Rule 90 values (1/3)(2/3)^k and (2/3)^j. Here a_k≥1 with equality only at k=0, and b_j≥1 with equality only at j=0. This proves the minimum.

For a complete even-length block ℓ, a_(ℓ−1)≤(3/2)^(ℓ/2), equality only at ℓ=2. For an odd-length block, a_(ℓ−1)≤(3/2)^floor(ℓ/2), with equality only at ℓ=1: every other such block has a_(ℓ−1)<4/3. The unfinished block contributes at most (3/2)^floor(j/2) times √5/2 if j is odd and times 1 if j is even, with equality only at j=0 or 1. Indeed b_1=√5/2 is the largest b_j. Summing the floors loses one factor of 3/2 for every two odd block lengths. For even n an odd tail would therefore lose a 3/2 factor and recover only √5/2. For odd n an even tail cannot gain √5/2 at all, and an odd tail is optimal only if every complete block has even length. This proves the maxima and uniqueness.

The same likelihood exponents hold for the limiting time coordinate of [Cauchy's Rule 90 strip](https://github.com/eliottcassidy2000/math/blob/ab7fad144af0bfd2ee0902bbfe0a838fb8c126be/research/cauchy-rule90-stern-dyadic-strip-census.md#exact-time-address-law-one-extra-cell-at-the-first-row); its single extra first-row atom disappears under normalization as the strip width grows. In particular, matching the support of both clocks does not make their time weights uniformly comparable, and the most distinguishing prefix is alternating rather than all ones.

```js
const L=1+Math.sqrt(5), X=3/L;
const rows=[[1,0,0]];
let cur=rows, checks=0;
for(let n=1;n<=18;n++){
  cur=cur.flatMap(([b,c,d])=>[[b+2*c+d,0,0],[d,b+2*c,b]]);
  let lo=Infinity,hi=0,iw=0;
  for(let i=0;i<cur.length;i++){
    const [b,c,d]=cur[i], h=i.toString(2).replace(/0/g,"").length;
    const r=(b+2*c/(L-2)+2*d/L)*X**n/2**h;
    if(r<lo)lo=r;if(r>hi){hi=r;iw=i}checks++;
  }
  const w="10".repeat(n>>1)+(n%2?"1":"");
  if(Math.abs(lo/X**n-1)>1e-11 || iw!==parseInt(w,2) ||
     Math.abs(hi/(X**n*1.5**(n>>1)*(n%2?Math.sqrt(5)/2:1))-1)>1e-11)throw Error(n);
}
console.log(checks);
```
