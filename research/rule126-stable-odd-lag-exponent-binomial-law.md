# Exact multiplicities and fluctuations of Rule 126 stable odd-lag counts

2026-12-19. Starting from the [three-state odd-lag parser](https://github.com/eliottcassidy2000/math/blob/300fd6287f305382710372b8340c42522c07a01c/research/rule126-odd-lag-power-three-parser-and-moments.md), choose g uniformly among the positive integers with exactly n binary digits. The odd lag is 2g+1. Let J be the exponent of 3 in its stable crossing count. This is a law across lag labels, not across physical columns.

For 0≤j<n the number of labels with J=j is exactly

    2^r binom(j+r,r)          if n−j=2r+1,
    2^(r−1) binom(j+r−1,r−1) if n−j=2r.

To see it, read bits from low to high as in the parser. A complete return to the start state consumes b repeated ℓ≥1 times and then 1−b. It contributes ℓ−1 to J, so it uses two bits not charged to J. An optional terminal run consumes b repeated ℓ≥1 times, contributes ℓ−1, and uses one uncharged bit. Decomposition at returns is unique. The final physical bit must be 1. If there is a terminal run its color is therefore fixed and the r complete returns have 2^r choices. If not, the last complete return must begin with 0 and the previous r−1 return colors are free. Distribute the j charged bits among the runs by weak composition. The two cases are determined by the parity of n−j, which gives the formulas.

**Typical exponent.** The normalized variable (J−n/3)/sqrt(8n/27) tends to a standard normal. To derive it from the same parser, write its two-state aggregate matrix in the basis of start mass and remembered-bit mass:

    T(z) = [[0,1],[2,z]],     λ(z)=(z+sqrt(z²+8))/2.

The final fixed high bit has nonzero Perron coefficient near z=1; the other eigenvalue has uniformly smaller modulus in a neighborhood there (at z=1 they are 2 and −1). The logarithm of E exp(tJ) is thus n·log(λ(exp t)/2) plus an analytic term bounded uniformly near t=0, with exponentially small remainder. Its first two derivatives per digit at t=0 are 1/3 and 8/27: the first derivative at z=exp t is z/sqrt(z²+8), and the second is 8z/(z²+8)^(3/2). Substitution at t proportional to n^(−1/2) and the moment-generating-function continuity theorem give the normalized limit. In contrast, the maximum exponent is n−1.

**Pointwise exponential rate.** If j/n→α in the open interval (0,1), the log probability divided by n tends to

    −log 2 + ((1−α)/2) log 2
           + ((1+α)/2) H((1−α)/(1+α)),

where H is binary entropy in natural logarithms. This follows immediately by Stirling in either parity class; it is a rate for individual exponent values, not only for cumulative tails.

Replay compares all 153 coefficients through bit length 17 with the original finite bit parser. It does not make any claim about Rule 30 or prime-gap heights.

```js
(() => {
function choose(n,k){let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r;}
function count(n,j){
 if(j<0||j>=n)return 0n;
 const k=n-j,r=k>>1;
 return k&1?(1n<<BigInt(r))*choose(j+r,r):(1n<<BigInt(r-1))*choose(j+r-1,r-1);
}
let checks=0;
for(let n=1;n<=17;n++){
 const f=Array(n).fill(0n);
 for(let g=2**(n-1);g<2**n;g++){
  let k=0,p=-1;
  for(let u=g;u;u>>=1){
   const b=u&1;if(p===-1)p=b;else if(p===b)k++;else p=-1;
  }
  f[k]++;
 }
 if(f.some((a,j)=>a!==count(n,j)))throw Error(n);
 checks+=f.length;
}
return checks;
})();
```
