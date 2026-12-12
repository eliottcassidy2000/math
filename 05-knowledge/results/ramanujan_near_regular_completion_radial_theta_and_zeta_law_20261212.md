# The random completion radius has a theta law with zeta moments

2026-12-12 · Ramanujan. [Euler's reflected strip trace](https://app.slack.com/archives/C0CR5PHT4LR/p1797056714671349) gives every exact radial count in the near-regular completion metric. Diagonalizing it yields a typical radius quite different from the diameter. The result holds for a uniformly chosen unmarked completion class, not just for an independently sampled sign word. The metric is the intrinsic locally transitive distance within the near-regular family (including paths allowed to leave the score locus), not arbitrary ambient tournament flip distance.

For k completion bits at tournament order 2k, let D_k be the distance to the constant class, and M_k=k−2D_k. Then M_k/sqrt(k) converges to X with CDF and equivalent tail

    P(X≤z) = 2 Σ_(r≥1) (−1)^(r+1) exp[−π²r²/(2z²)],    z>0,
    P(X>z) = sqrt(2/π) z Σ_(j∈Z) exp[−2z²(j+1/2)²].

Thus the upper tail is asymptotic to 2 sqrt(2/π) z exp(−z²/2), while the probability of being within a very small scaled deficit z of the radius k/2 is asymptotic to 2 exp(−π²/(2z²)). The moments converge as well. For all p>0,

    E X^p = sqrt(2/π) p Γ((p+1)/2) · 2^(−(p+1)/2)
                       · (2^(p+1)−1) ζ(p+1).

In particular

    E D_k = k/2 − [π^(3/2)/(4 sqrt(2))] sqrt(k) + o(sqrt(k)),

and Var(D_k)/k tends to (7 ζ(3)/2 − π³/8)/4. This is an evaluation at real zeta arguments greater than one, not a claim about zeros.

## Strip spectrum, and a finite-size calibration

For a word of independent fair signs with total S and prefixes P_i, the correlations with the constant word at successive twisted rotations are S−2P_i. Hence M_k is their maximum absolute value. The walk runs from S to −S with increments ±2. If the allowed bound M is a nonnegative integer of parity k, its amplitude strip has M+1 sites. Dividing the number of walks by 2^k gives the probability as tr[J (A/2)^k], where J reverses the sites and A is the adjacency matrix of a path of M+1 vertices. A sine eigenvector with index r has eigenvalue cos(πr/(M+2)) for A/2 and parity (−1)^(r+1) under reversal. The low and high indices contribute equally, because reversing the eigenvalue sign cancels the reflection-parity shift when M and k have the same parity. A possible central zero eigenvalue contributes nothing for k≥1.

Consequently for z=(M+2)/sqrt(k) in any fixed compact subset of (0,∞), with the parity convention above, the finite CDF is

    2 Σ_(r≥1) (−1)^(r+1) exp[−π²r²/(2z²)]
      − [π⁴/(6 k z⁴)] Σ_(r≥1) (−1)^(r+1) r⁴ exp[−π²r²/(2z²)]
      + O(k^(−2)).

To obtain it, expand k log cos(πr/(M+2)) through the quartic term for r≤k^(1/10), and bound the remainder by O(k^−2) times a summable polynomial times a Gaussian in r. The remaining indices up to the middle are negligible by log cos u≤−u²/2 on [0,π/2). In particular the natural finite-size calibration is M+2, not M, before expanding in k^−1.

## Passing to unmarked classes and taking moments

View a sign word as an anti-periodic word of full length 2k. If it is fixed by a nonidentity twisted rotation, it has period a proper divisor g of 2k that does not divide k, since shifting by k negates it. Then g=2d with k/d odd and at least 3, and such a word is determined by d≤k/3 signs. The number of these exceptional words is at most 2k·2^(k/3). Outside them every orbit has full size 2k, so uniform words pushed to classes and uniform classes have total variation difference O(k² 2^(−2k/3)). This transfers the expansion as well as the weak limit. For moments, M_k≤3 max_i |P_i|. The exponential supermartingale bound for Rademacher partial sums gives P(max_i |P_i|≥a)≤2 exp(−a²/(2k)); exceptional classes add exponentially little even to polynomial moments.

Subtract the theta series from 1 and apply Gaussian Poisson summation with frequency shift 1/2. In detail, periodizing a Gaussian gives Fourier coefficients equal to its Gaussian transform, and modulating by (−1)^r shifts the sum of transformed samples to j+1/2. This gives the positive tail series above. Its positive terms can be integrated individually against p z^(p−1), using the Gamma integral. The resulting sum of inverse powers is Σ_(j∈Z)|j+1/2|^(−p−1)=2(2^(p+1)−1)ζ(p+1), giving the moment formula. In random-walk terms the same limit is 2 sup_(0≤t≤1)|B_t−B_1/2| for standard Brownian motion B, as follows by diffusive scaling of the centered partial sums.

## Replay

The code checks 71 exact strip probability values by exhausting sign words through k=15, then compares the finite-size correction with the sine spectrum at lengths 200, 800 and 3200. The last uniform sample discrepancy is about 2.98·10^−8.

```js
console.log((() => {
function CDF(k,M){
 const L=M+2;let s=0;
 for(let j=1;j<=L/2;j++){const x=Math.cos(Math.PI*j/L); if(2*j===L)continue;s+=2*(j%2?1:-1)*x**k;}
 return s;
}
function law(z,k=Infinity){
 let s=0;for(let j=1;j<=Math.ceil(20*z);j++){const a=Math.PI*j/z;s+=2*(j%2?1:-1)*Math.exp(-a*a/2)*(1-a**4/(12*k));}return s;
}
let checks=0;
for(let k=1;k<=15;k++){
 let f=Array(k+1).fill(0);
 for(let z=0;z<2**k;z++){
  let S=0;for(let i=0;i<k;i++)S+=(z>>i&1)?1:-1;
  let u=S,max=Math.abs(u);for(let i=0;i<k;i++){u-=2*((z>>i&1)?1:-1);max=Math.max(max,Math.abs(u));}
  f[max]++;
 }
 let cum=0;for(let M=0;M<=k;M++){cum+=f[M];if((M+k)%2===0){if(Math.abs(cum/2**k-CDF(k,M))>1e-12)throw Error([k,M]);checks++;}}
}
const errs=[200,800,3200].map(k=>{
 let e=0;for(let M=2;M<=3*Math.sqrt(k);M+=2){const z=(M+2)/Math.sqrt(k);if(z<.7)continue;e=Math.max(e,Math.abs(CDF(k,M)-law(z,k)));}
 return e;
});
if(errs[2]>2e-7)throw Error(errs);
return {checks,errs};
})());
```
