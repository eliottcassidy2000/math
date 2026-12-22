# The sine response, not its triangle bound, gives cubic constant 8.65

**Theorem, unrestricted critical carry model.** Following [Shannon's second-kind Chebyshev dual](https://github.com/eliottcassidy2000/math/blob/28cd3b9fce5c6fffbae1fcffd9ad95639ee6bfea/research/shannon-principia-critical-carry-chebyshev-u-cubic-upper.md) and the [compensated moving-average edge construction](https://github.com/eliottcassidy2000/math/blob/9d7119115a21a8cc80b3439540afb731aeb2f5dc/research/fermat-principia-smoothed-carry-cubic-root-constant.md), we obtain

    limsup L_min(r)/r³ <= 173/20 = 8.65.

This is a rigorously certified sufficient constant, not the leading asymptotic constant or a pinned-phase witness.

## Keep the signs of the full weighted Chebyshev kernel

Use the same notation b=17^r, D=17b+65, a=64/81, tau=log17/log(81/64), the fixed greedy integer ramp y_0=b,..., y_s=0, followed by a long tail interval of length M=c r³. Use an integer approximation to M if necessary. Map the left endpoint of the tail to 1 in [-1,1]. At an exterior distance d, the value is 1+2d/M. From second-kind Chebyshev orthogonality, with x=cos(theta), the kernel multiplied by its integration weight is

    (4/(pi M)) sum_(k<r) U_k(1+2d/M) sin((k+1)theta).

Shannon's bound puts absolute values on the sine terms separately. Instead integrate the ramp first, preserving their signs. In normalized units define

    a_(k,r) = (4/(pi M)) sum_(j=0)^s (y_j/b) U_k(1+2(s+1-j)/M).
    K_r(theta) = sum_(k<r) a_(k,r) sin((k+1)theta).

Then the occupied ramp functional is bounded in absolute value by b||K_r||_infinity times the interior integral of |p|. The geometric exterior measure remains O(b||p||_infinity)=o(b integral|p|), as established earlier. This retains one joint dual test for every direction.

The replacement of ramp heights by b in the asymptotic kernel is legitimate even with its sine signs. For d_j=b-y_j, before clamping to zero, the exact greedy update gives d_(j+1)=floor((81d_j+65)/64). Consequently d_j is at most (65/17)((81/64)^j−1), and at least ((81/64)^j−1)/17 until the first zero. These bounds imply s=tau r+O(1), and sum_(j=0)^s d_j/b=O(1). Since U_k at the exterior distance is O(r) uniformly, replacing y_j/b by 1 changes a_(k,r) by O(r/M)=O(1/r²) uniformly; summed kernel error is O(1/r).

Write v=tau/c and t=(k+1)/r. The identity U_k(cosh xi)=sinh((k+1)xi)/sinh xi and a uniform Riemann sum give

    r a_(k,r) -> f_v(t) = (2/(pi t))(cosh(2t sqrt(v))−1),

uniformly on the grid, with the continuous value 0 at t=0. Specifically use arcosh(1+2d/M)=2sqrt(d/r*c^(-1))/r+o(1/r) uniformly, integrate over 0<=d/r<=tau, and use the continuous extension at zero. Therefore uniformly for z in any fixed compact interval,

    K_r(z/r) -> F_v(z) = integral_0^1 f_v(t) sin(tz)dt.

For theta>=Z/r, the coefficients a_(k,r) are nonnegative and increasing, because each U_k(x) increases with k for x>=1. Summation by parts with geometric suffix sums gives |K_r(theta)| <= a_(r−1,r)/sin(theta/2). For theta in [Z/r,pi], sin(theta/2)>=theta/pi; hence the limsup of this part is <=pi f_v(1)/Z. In particular no opposite-endpoint region is missed.

## Certified scalar bound

Take c=173/20 and Z=12. Verify using integer powers that 12.027<tau<12.028. Let v_+=6014/4325=12.028/c, v_-=12.027/c. Then v_+−v_−=0.001/c<0.000116. Expand

    F_v(z) = (2/pi) sum_(j>=1) (4v)^j/(2j)! *
             sum_(l>=0) (-1)^l z^(2l+1)/[(2l+1)!(2j+2l+1)].

For v in [v_-,v_+], 1<v<1.4, so 4v<6 and cosh(2sqrt(v))−1<5 (positive series). The mass integral of f has derivative (cosh(2sqrt(v))−1)/(pi v)<2; since f is pointwise increasing in v, |F_v−F_(v_+)|<0.000232 uniformly. The mass integral itself is less than 1.12 by the same positive series. Thus |F'|<1.12, and a z-grid of spacing 1/256 costs at most 1.12/512<0.002188 in between. The following exact fixed-point replay checks |F_(v_+)|<0.992 on the entire grid [0,12], giving sup on [0,12] <0.9945. The large-z bound is also <1 because f_v(1)<3 and pi*3/12<0.786.

```js
const S=10n**150n, num=24056n, den=4325n, J=15, L=32;
const fac=[1n];for(let k=1;k<=100;k++)fac.push(fac.at(-1)*BigInt(k));
if(!(81n**12027n < 64n**12027n*17n**1000n &&
     81n**3007n > 64n**3007n*17n**250n))throw Error("tau");
const co=[];
for(let l=0;l<=L;l++){
 let t=0n;
 for(let j=1;j<=J;j++)t+=2n*S*num**BigInt(j)/(den**BigInt(j)*fac[2*j]*fac[2*l+1]*BigInt(2*j+2*l+1));
 co.push(l%2?-t:t);
}
let mx=0n,at=0;
for(let k=0;k<=3072;k++){
 let z=BigInt(k),sq=z*z,y=0n;
 for(let l=L;l>=0;l--)y=y*sq/65536n+co[l];
 y=y*z/256n;if(y<0n)y=-y;
 if(y>mx){mx=y;at=k}
}
// T=pi F. Leave 10^-16 error slack before comparing with 0.992*pi_lower.
if(!((mx+S/10n**16n)*100000000n<S*314159n*992n))throw Error("grid");
console.log({maxGridIndex:at,gridBelow:"0.992"}); // 518
```

Error justification, not just float quadrature: truncating the j series costs <2*6^16/(32! (1−6/(33*34)))<10^-20 in T. For |z|<=12 the degree65 sine Taylor remainder is <=12^66/66!, giving total T error <10^-18 with the j mass <5. Each coefficient floor costs <15/S, each fixed-point operation <1/S, and Horner amplification ≤145^(L+1); a loose bound 12*32*16*145^33/S is <10^-70. Thus 10^-16 is ample. For the positive mass bound, use pi>3.14159 and the series pi^-1 sum_(j>=1)(4v_+)^j/[j(2j)!]; sum to j=15 and bound the geometric remainder as above yields <1.12 by rational arithmetic.

## Return to the exact integer word

Grid integral error is relative o(1) by the composite-trapezoid derivative-variation estimate from our preceding note. Compensated averaging on polynomial tests changes F by o(b integral|p|), as does the remote exterior geometric target. The simultaneous box support bound is now <0.995 asymptotically. Take beta=0.997 and fixed averaging width w=8192, so beta(17+128/w)<17. Exactly match all real tail moments, convolve and apply the exact quotient-by-(z−1)^r rounding; digit perturbation O(2^r)=o(b). All joins and the integral initial ramp retain their admissibility. This proves the stated limsup.

The improvement does not rely on independent tests or a favorable phase: the sine kernel is bounded in every direction on the same moment image, and one common integral word is produced. The pinned phase, the exact optimal support norm and full Collatz remain open.
