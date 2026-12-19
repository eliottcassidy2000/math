# The shifted octahedral chart cannot reuse the one-axis, fixed-separation Pell construction

There are [actual +2 anchor repairs](https://github.com/eliottcassidy2000/math/blob/1c6927eb97da91a93d2337bde424ee2c8c7b0b20/research/nemenyi-pollock-octahedral-unit-index-repair-exact-hits-and-affine-no-go.md) for the target 5m³ with reserved indices m−s,m+2,m+s and four companions averaging m. Here is an effective obstruction to one particular attempt at extending a successful packet: **for any fixed integer s and fixed integer separation A−B, fixing the third FCC axis C to one rational affine function of m permits only finitely many positive integral packets**. Neither the axis alone nor a separation varying with m is ruled out. In the pinned (unshifted) chart the same strategy can give Pell families.

Put L=A+B, R=A−B and C=(um+v)/w with integers u,v,w and w>0. The exact +2 cubic equation gives

    3(2m+C)L² =
        2m³−24m²−2(31+12s²)m−36
        −(6m−3C)R²−12mC².

At any positive packet, |C|<2m by the complementary pair sums. More strongly, C²≤m²/6: the other two squares plus (C/m)AB are nonnegative for |C|<2m, and the exact +2 expression for (6mQ+6ABC)/(6m) is less than m²/6. Consequently the case u=−2w allows only bounded positive m. Assume henceforth h=2w+u≠0 and put ℓ=hm+v. Multiplying by w² and reducing modulo ℓ replaces wC by −2wm, so integrality implies ℓ divides 2w²P(m), where

    P(t)=23t³+12t²+(31+12s²+6R²)t+18.

Multiplying by h³ and replacing hm by −v then gives the fixed divisor test

    ℓ divides 2w² h³ P(−v/h).

Importantly this integer is **never zero**. Indeed P is strictly increasing (its derivative has negative discriminant) and its sole real zero lies between −1 and 0. If rational it would be t=j/23 in lowest terms with j<0, |j| dividing 18 by the rational root theorem. But multiplying P(j/23)=0 by 23² and reducing mod 23 gives j²(j+12)≡0, forcing j=−12 in that interval, which does not divide 18. Thus the revealed linear factor cannot cancel, and the finitely many divisors of the fixed integer bound the roots. This is an arithmetic bound, not a heuristic from the genus of a curve. By contrast, at d=0 the corresponding polynomial has a zero at t=0, leaving the door open for the centered Pell construction.

## An exact first-hit example

At the first displaced root m=50 the chart with s=1 can use (A,B,C)=(14,8,6). Try to extend it by setting C=m/5−4 and leaving R=6. The fixed divisor is 44,376,900. Requiring positive ℓ, integral C, m≥4 and m not divisible by 4 leaves only m=50,6345,201715. The last two give nonintegral L², so this affine axis and fixed separation produce exactly the one root for this chart. (Here ℓ>0 already follows from |C|<2m.)

```js
const F=44376900n, out=[];
for(let j=1n;j*j<=F;j++)if(F%j===0n)for(const ell of (j*j===F?[j]:[j,F/j])){
 if((ell+20n)%11n)continue;
 const m=(ell+20n)/11n;
 if(m<4n||m%4n===0n||m%5n)continue;
 const C=m/5n-4n, R=6n;
 const N=2n*m**3n-24n*m*m-86n*m-36n-(6n*m-3n*C)*R*R-12n*m*C*C;
 if(N%(6n*m+3n*C)===0n)out.push([m.toString(),(N/(6n*m+3n*C)).toString()]);
}
if(JSON.stringify(out)!=='[["50","484"]]')throw Error(JSON.stringify(out));
```

The [centered moment-preserving rotations](https://github.com/eliottcassidy2000/math/blob/89a69d34a3e3f014efb5c7ff2caecac5859146a0/research/cauchy-pollock-moment-preserving-rotation-twin-pell.md) and this obstruction therefore concern different carriers: exact Pollock twins at centered targets can have an invariant Pell continuation, while after the +2 shift an affine axis combined with a fixed transverse separation cannot. A shifted search needs at least that separation to vary or the chosen axis to be genuinely nonlinear.
