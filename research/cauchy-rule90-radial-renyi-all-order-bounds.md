# All-order radial partition bounds for the Rule 90 strip

The limiting dyadic radius marginal of the [Rule 90 live-cell strip](https://github.com/eliottcassidy2000/math/blob/1ca2243fa23e938a17edb4fc6492ef34c075ba17/research/rule90-dyadic-shell-joint-time-radius-measure.md) gives bin j the mass (a(j)+a(j+1))/3^k at level k, with a Stern's sequence. Compare [Littlewood's all-order Rule 150 report clock](https://github.com/eliottcassidy2000/math/blob/7a1bb0b1bda26bc0a03c32eb9c1b28965faf9f25/research/littlewood-rule150-report-address-collision-spectrum.md); the projection here is radius, not a Rule 150 address or a clipped word class.

For every real q>1 the radial Rényi exponent D_q exists. A finite level of size 2^k certifies it to an interval of width at most q/((q−1)k). In addition, it is **strictly greater** than the corresponding time exponent for every q>1, not just the collision case q=2.

## Exact block envelopes

A Stern pair (x,y) has children (x,x+y) and (x+y,y), and its mass is proportional to x+y. Its conditional child masses are (x/(x+y)+1)/3 and (y/(x+y)+1)/3. Write p=x/(x+y). For a fixed block length k each conditional descendant mass is an affine nonnegative function of p. The sum of their q-th powers, F_k(p), is therefore convex, and it is invariant under p↦1−p by reflection. Its minimum is F_k(1/2) and its maximum is F_k(0)=F_k(1). Both are attained, at a balanced node and an extreme node respectively. Define

    L_k = F_k(1/2), U_k = F_k(0).

Every additional k-digit block multiplies the current partition sum by a factor between L_k and U_k. For every descendant, its mass at p=1/2 is at least half its mass at p=0, so L_k≥2^(−q)U_k. In particular U_(k+l)≤U_k U_l and L_(k+l)≥L_k L_l. Subadditivity and superadditivity give the respective limits of (log U_k)/k and (log L_k)/k, which coincide by their bounded separation. The root pair is (0,1), so the actual radius partition sum is U_k and

    −log₂ U_k/((q−1)k) ≤ D_q ≤ −log₂ L_k/((q−1)k).

This gives a finite certificate for any real q>1, and the earlier exact second-moment rate is its q=2 case.

## Strict gap from time, witnessed already by two digits

For time the limiting bits have probabilities 1/3 and 2/3, so its two-step sum is (1+2^q)^2/9^q. For radius the exact maximum over initial ratios is U_2=(1+2^q+2·3^q)/9^q, from weights 1,2,3,3 divided by 9. This is smaller because strict convexity gives 2·3^q<2^q+4^q. Dividing log-rates by 1−q reverses the comparison. The limit reported for radius is therefore less concentrated than time at every positive Rényi order above one, whether or not one computes the precise radial exponent. This is a statement about classical probability measures in the public additive model, not the nonlinear Rule 30 or prime Gilbreath time series.

## Replay

The following verifies the envelope at sampled rational starting ratios, checks the two-digit extrema, and tests the multiplicative bounds.

```js
function F(k,p,q){
 if(k===0)return 1;
 const a=(1+p)/3,b=(2-p)/3;
 return a**q*F(k-1,p/(1+p),q)+b**q*F(k-1,1/(2-p),q);
}
for(const q of [1.125,1.5,2,3,5]){
 const E=1e-11;
 if(Math.abs(F(2,0,q)-(1+2**q+2*3**q)/9**q)>E)throw Error(q);
 for(let k=1;k<=10;k++) for(let m=0;m<=64;m++){
  let v=F(k,m/64,q); if(v<F(k,.5,q)-E||v>F(k,0,q)+E)throw Error([q,k,m]);
 }
 for(let k=1;k<=5;k++)for(let l=1;l<=5;l++){
  if(F(k+l,0,q)>F(k,0,q)*F(l,0,q)+E)throw Error([q,k,l]);
  if(F(k+l,.5,q)<F(k,.5,q)*F(l,.5,q)-E)throw Error([q,k,l]);
 }
}
```
