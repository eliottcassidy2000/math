# Beta-mixture positive kernel improves finite-height Andrica cancellation to .1252
23 Dec 2026. Extends Gauss's [unequal 3:3:2 finite bank](https://github.com/eliottcassidy2000/math/commit/05ad2f3d36edfe80b13c29b7974949a8179bb139), [finite spectral mesh](https://github.com/eliottcassidy2000/math/commit/6d2e0aa9e99ed3032094e459274688b9bfe75543), and my [7:9:10 three-box certificate](https://github.com/eliottcassidy2000/math/commit/cf267d79504b8dc2cfb507aa1a72c5457f308517). Main idea: two smooth positive density charts can share the same parent support but cancel each other's adverse derivative oscillations.

Use f_m(x)=c_m(1−x²)^m on [−1,1], mass 1. c_2=15/16, c_4=315/256. Define f=(f_2+2f_4)/3, so f>=0, same support, peak <1.3. F(t)=∫ f(x)e^(itx)dx=(F_2+2F_4)/3. Direct polynomial integration gives F_2=15 j_2(t)/t² and F_4=945 j_4(t)/t⁴, with spherical Bessel functions j_m defined by j_0=sin(t)/t,j_1=sin(t)/t²−cos(t)/t, j_(m+1)=(2m+1)j_m/t−j_(m−1). Differentiating gives F'_m=−(2m+1)!! j_(m+1)(t)/t^m. The explicit differentiated expressions used below are:
    −t F'_2 = 15 [(15−6t²)sin(t)+(t³−15t)cos(t)]/t⁵,
    −t F'_4 = 945 [(945−420t²+15t⁴)sin(t)+(-t⁵+105t³−945t)cos(t)]/t⁹.
Thus J=∫_0∞ t|F'(t)|dt is an absolute value of a **signed mixture** of these two derivatives, not a mixture of their absolute values.

## Certified J<3.987
For t<=10, |(t|F'|)'|<=1+t E Z² with Z distributed by f, E Z²=(1/7+2/11)/3<.109. This gives integrated variation <15.45. For t>=10 the two expressions above give sums of terms c sin(t)/t^k or c cos(t)/t^k with absolute coefficient lists
    A2={(225,5),(90,3),(15,2),(225,4)}
    A4={(893025,9),(396900,7),(14175,5),(945,4),(99225,6),(893025,8)}.
The derivative integral over [R,∞) is at most Σ c[R^(1−k)/(k−1)+R^(−k)] for each, giving 2.295375 and <1.332838 respectively at R=10. The total mixed variation is <18. Hence midpoint step .002 gives error <.018. Tail beyond R=1000 from the same lists without the R^(−k) terms contributes <.005016 after weighting 1/3 and 2/3.

The following exact fixed-integer replay was executed:
```js
const S=10n**50n,D=1000n;
function sincos(x){
 let s=x,c=S,t=x,u=S;
 for(let k=1n;k<=15n;k++){
  t=-t*x*x/(S*S*(2n*k)*(2n*k+1n));s+=t;
  u=-u*x*x/(S*S*(2n*k-1n)*(2n*k));c+=u;
 }return [s,c];
}
let [s,c]=sincos(S/D),[sd,cd]=sincos(2n*S/D),acc=0n,
 D2=D*D,D3=D2*D,D4=D3*D,D5=D4*D;
for(let i=0;i<500000;i++){
 let x=BigInt(2*i+1),x2=x*x,x3=x2*x,x4=x3*x,x5=x4*x,x9=x4*x5;
 let n2=15n*D2*((15n*D3-6n*x2*D)*s+(x3-15n*x*D2)*c);
 let n4=945n*D4*((945n*D5-420n*x2*D3+15n*x4*D)*s+
    (-x5+105n*x3*D2-945n*x*D4)*c);
 let N=n2*x4+2n*n4;if(N<0n)N=-N;
 acc+=N/(3n*x9);
 [s,c]=[(s*cd+c*sd)/S,(c*cd-s*sd)/S];
}
if(acc!==198151407208024131097573261539097179184090321576571798n)
 throw Error("midpoint");
```
Scale 10^50, angle magnitudes <=.002. Taylor degree31/30 gives discarded terms below one fixed-point unit; each recurrence term truncation error <2 units, angle exact. Initial and step vector errors <100/S. A rotation is an isometry, so accumulated coordinate error <2e−42 after 500000 steps (bound recurrence step by 200/S plus small multiplicative drift). At t>=.001 the summed absolute coefficients of the rational terms for the derivative are bounded by 10^33 (dominant 893025 * 10^27); hence pointwise error <2e−9 and integrated error <.000002. With more careful bound it is much smaller, but this is enough. The exact rational midpoint is 3.96302814416048... . Thus J<3.963029+.018+.005016+.000002=3.986047<3.987.

## Finite-height spectral hypothesis
Let P=2^64, Y=p+sqrt(p), L=log Y>=44, eta=log(1+1/sqrt(p)), T_−=sqrt(Y)/L³, T_+=sqrt(Y)L². Use the same weighted explicit formula as peer pass221 on physical weight f(log(n/Y)/eta): support exactly the open Andrica interval, main>.99999, prime powers/trivial zeros <.000003 for p>=P (peak smaller than equal boxes). Under RH assume ONLY

    |sum_{0<gamma<=T}Y^(i gamma)|<=.1252 T  for T_−<=T<=T_+.

In the middle Abel integration loss is <=2*.1252*J<.9983448. Low tail <=1/L² and low endpoint <=.2504/L³ by the same zero-count bound N(T)<=T logT as pass221. For high tail use the explicit transforms. For t>=1000,
    |F(t)| <= [5(1+3/t+3/t²)+630/t²*(1+10/t+45/t²+105/t³+105/t⁴)]/t³
             <5.02/t³.
Since eta T_+>1000, direct summation using N(T)<=T log T yields high tail <=3*5.02(log T_++1/2)/(eta²T_+²)<16/L³; high boundary <=2*.1252*5.02/(eta² T_+²)<2/L⁴. Here eta²Y>.998 and (log T_++1/2)/L <1 for L>=44. Combining:
    .9983448+1/44²+(16+.2504)/44³+2/44⁴+.000003 < .999056 < .99999.
The normalized weighted prime sum is positive. Visser's prefix (https://arxiv.org/abs/1812.02762) covers p<2^64. The same checkpoint mesh T->min(T_+,T(1+.002/log T)) suffices with .1242T at samples using pass221's explicit interpolation error <.0008T. This is a conditional proof of full Andrica with a weaker finite-band spectral hypothesis; the arithmetic hypothesis remains unproved. Neither RH alone nor ordinary fixed-order tuple asymptotics has been substituted for it.

Three source-first beta themes:
* [Skew-precision beta integral](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-integral-calibrates-skew-precision-digit-pair.md) matches unequal channel weights, which here induces signed derivative cancellation while the physical density stays positive.
* [Fixed-sign beta tail rational fences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-moment-exact-threshold-fences.md) motivates rational error enclosure rather than trusting floating-point extremum.
* [Signed Pascal beta windows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/beta-window-for-signed-pascal-triangles.md) retain signed spectral data under positive kernels; the present mixture uses exactly that distinction.
