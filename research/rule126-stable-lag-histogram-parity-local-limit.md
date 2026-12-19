# Rule 126 stable lag multiplicities: an exact histogram and a two-parity Gaussian

This extends the [three-state odd-lag parser](https://github.com/eliottcassidy2000/math/blob/300fd6287f305382710372b8340c42522c07a01c/research/rule126-odd-lag-power-three-parser-and-moments.md). Take h=2g+1 with g an n-bit positive integer, and write K=log_3 C(h), where C counts stabilized crossings at that lag. For 0≤k<n, put n−k=2b+ε with ε∈{0,1}. Then the exact number of lags with K=k is
```
2^(b+ε−1) binom(k+b+ε−1,k).
```
A lag chosen uniformly has K near n/3, but choosing a crossing uniformly from this bank weights each lag by C(h) and puts K near 3n/√17. Both have fluctuations of order √n. The local law keeps a parity oscillation not seen by the Gaussian weak limit.

## Reversible histogram proof

For the inherited parser, distinguish the reset state from either active state. Each completed excursion from reset chooses a bit, repeats it a number of times, then consumes the opposite bit to reset. A terminal incomplete excursion chooses a bit and repeats it, with no opposite bit. There are b completed excursions and ε incomplete ones, because all n−k nonloop letters are entrances or exits. Distribute k loop letters as a weak composition into b+ε bins. Each excursion freely chooses its starting bit. Complementing every bit preserves every loop and toggles the high bit; exactly one word in each complement pair has high bit 1. This gives the formula. It also gives a bijective rank/unrank description of the actual lag g, not of its physical crossing columns.

## Gaussian shape with exact leading parity factor

For a fixed real z>0 draw a lag with probability proportional to z^K. Define λ=(z+√(z²+8))/2, μ=(z−√(z²+8))/2, α=z/√(z²+8), and v=8z/(z²+8)^(3/2). At integers k with |k−nα|=O(√n),
```
Pr_z(K=k) = [1 + (−1)^(n+k) r(z)] exp(−(k−nα)^2/(2nv))/√(2πnv) + o(n^(−1/2)),
r(z)=−(2+μ)/(2−μ).
```
For uniform lags z=1, v=8/27 and the two prefactors are 2/3 and 4/3. For uniform physical crossing triples over the same bank, z=3. Here every lag must be stabilized first, e.g. take the reset width at least twice the largest lag using the [stable-count theorem](https://github.com/eliottcassidy2000/math/blob/89c961342e1ccf496dd9641a62be458073b5216b/research/rule126-cross-reset-stable-lag-doubling-and-carry-reader.md).

To verify the local law, remove the common factor 1/2 from the exact-n-bit generating polynomial. The resulting free-word polynomial F_n satisfies F_0=1, F_1=2, F_(n+2)=z F_(n+1)+2 F_n (sum the two occupancy states). Its leading coefficient in the spectral expansion is (2−μ)/(λ−μ). At −z the leading eigenvalue is −λ and its coefficient is −(2+μ)/(λ−μ). At a complex argument w on |w|=z, any eigenvalue ξ satisfies |ξ|²≤z|ξ|+2, with equality only when ξ² is positive real and wξ is nonnegative real, so only at ±z. On a compact set away from those two points the normalized powers decay exponentially (a repeated-root polynomial factor does not matter). Near z, the Taylor expansion of log λ(z exp(iθ)) has linear coefficient iα and quadratic coefficient −v/2. The same expansion near −z applies to the eigenvalue −λ(z exp(iθ)). Fourier inversion gives the two Gaussian contributions, the second multiplied by (−1)^(n+k) and the coefficient ratio r(z). Dominated convergence on the rescaled neighborhoods gives the displayed uniform error for bounded scaled displacement. This establishes the parity effect without assuming independence of adjacent input digits after choosing a triple.

## Replay

The following checks all 131,071 positive addresses of lengths 1–17, using the three-state parser rather than the composition formula for the measured counts.

```js
const choose=(n,k)=>{if(n<k)return 0;let c=1;for(let i=1;i<=k;i++)c=c*(n-k+i)/i;return Math.round(c);};
for(let n=1;n<=17;n++){
 const a=Array(n).fill(0);
 for(let g=1<<(n-1);g<1<<n;g++){
  let q=-1,k=0;
  for(let i=0;i<n;i++){
   const v=g>>i&1;
   if(q<0)q=v;else if(q===v)k++;else q=-1;
  }
  a[k]++;
 }
 for(let k=0;k<n;k++){
  const r=n-k,b=r>>1,e=r&1;
  if(2**(b+e-1)*choose(k+b+e-1,k)!==a[k])throw Error([n,k]);
 }
}
```

Rule 126 stable odd lags only. This does not establish a Rule 30 prize or a prime-gap claim.
