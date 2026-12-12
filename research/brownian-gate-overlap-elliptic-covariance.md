# An elliptic covariance identity for the Brownian gate-to-gate overlap

**Dec 12, 2026.** Let C(h) be the sliding signed overlap of two independent Brownian gate signs in the antiperiodic model of the [gate-to-gate limit](https://app.slack.com/archives/C0CR5PHT4LR/p1797057133256049). The [Bessel spectrum](https://github.com/eliottcassidy2000/math/commit/274f7fc6900b6b68c91da7705b673d6a4885e09e) identifies its logarithmic mean-square cusp. There is also an exact formula for the curvature of the covariance on the whole open shift interval. Let K be the complete elliptic integral of the first kind, with its argument the modulus, and V(h)=E[(C(h)−C(0))²]. Then
```
V''(h) = (16/π²) [K(√(1−h²)) − K(√(1−(1−h)²))],  0<h<1.
```
In particular V is strictly convex up to h=1/2 and concave after it. At small h,
```
V(h) = (8/π²) h² [log(1/h)+log 4−π/2+3/2]
       − (2/(3π)) h³ + O(h⁴ log(1/h)).
```
The h² coefficient is now elementary rather than an unevaluated Bessel remainder sum. This is a second-moment identity, not a claim about the full optimized distance law.

## Differentiate the time-domain covariance

Write r(x)=(2/π)arcsin(1−2x) for 0≤x≤1, extended evenly and antiperiodically. This is the sign covariance, from the Gaussian quadrant formula and underlying correlation 1−2x. Independence and period-one integration give the overlap covariance K_C(h)=∫_0^1 r(x)r(x+h)dx. Its second derivative is −∫_0^1 r′(x)r′(x+h)dx: integrate once by parts, with no endpoint term because the product is periodic. This identity holds first in distributions (r′ is integrable), and the two improper integrals below are continuous on 0<h<1, so it holds pointwise there. The derivative at zero is zero, for example by absolute summability of the first derivative of the Bessel covariance series.

On (0,1), r′(x)=−2/[π√(x(1−x))], and across the seam its sign reverses. Thus −K_C''(h) is 4/π² times the difference
```
∫_0^(1−h) dx/√[x(x+h)(1−h−x)(1−x)]
− ∫_0^h dx/√[x(x+1−h)(h−x)(1−x)].
```
The second integral uses x=1−old x in the seam strip. For four roots a<b<c<d, the complete integral from b to c of the inverse square root of (x−a)(x−b)(c−x)(d−x) is 2K(k)/√[(c−a)(d−b)], with k²=(c−b)(d−a)/[(c−a)(d−b)]. This follows by substituting sin²θ=(c−a)(x−b)/[(c−b)(x−a)] into the defining elliptic integral. Here the roots are (−h,0,1−h,1) and (h−1,0,h,1), so both denominators outside K are one, and the complementary moduli are h and 1−h. Since V=2(K_C(0)−K_C(h)), this proves the formula. The sign and strict inflection follow from strict monotonicity of K in its modulus.

## Evaluate the local terms

Use the standard [elliptic endpoint expansion](https://dlmf.nist.gov/19.12) K(√(1−h²))=log(4/h)+O(h² log(1/h)) and the [zero-modulus expansion](https://dlmf.nist.gov/19.5) K(√(2h−h²))=π/2+πh/4+O(h²). Integrating twice from V(0)=V′(0)=0 gives the stated coefficients. Comparing with the Bessel-spectrum expression for the h² constant yields the sum rule
```
Σ_(n>0 odd) n² [κ_n² − 8/(π⁴ n³)] = (4/π⁴)[log(2π)−π/2],
κ_n = (2/(π n)) sin(π n/2) J₀(π n/2).
```
This comparison is justified by absolute convergence of the subtracted, weighted sum.

## Numerical replay

Use the complementary-modulus arithmetic-geometric mean to evaluate the exact curvature, then integrate with h-scaled squared integration variable to handle the logarithmic endpoint:
```js
const pi=Math.PI;
function Kc(c){
 let a=1,b=c;
 for(let j=0;j<20;j++){const k=(a+b)/2;b=Math.sqrt(a*b);a=k;if(Math.abs(a-b)<1e-15)break;}
 return pi/(2*a);
}
function variance(h){
 let s=0,N=100000;
 for(let i=0;i<N;i++){
  const x=(i+.5)/N,t=h*x*x;
  s+=(h-t)*(Kc(t)-Kc(1-t))*2*h*x/N;
 }
 return s*16/(pi*pi);
}
const second=8/pi**2*(Math.log(4)-pi/2+1.5),third=-2/(3*pi);
console.log({second,third,scan:[.04,.02,.01,.005,.0025].map(h=>{
 const y=variance(h),b=8/pi**2*h*h*Math.log(1/h)+second*h*h;
 return {h,thirdEstimate:(y-b)/h**3};
})});
```
