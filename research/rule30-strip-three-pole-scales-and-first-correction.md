# The signed Rule 30 strip has three loss scales

The [gap-share scaling](https://github.com/eliottcassidy2000/math/blob/c66a8e08a019ba0f383004794c6c5a0fe619e2a1/research/rule30-gap-share-joint-imaginary-pole-scaling.md) isolates the imaginary roots at loss weight y=s b^−1/2. The real gap-share roots and the [elapsed-share pole family](https://github.com/eliottcassidy2000/math/blob/1003d04023f5206c6ffa1027ea89b72963fba059/research/rule30-elapsed-share-all-laurent-orders-single-pole.md) have different critical exponents. The statements use the full signed loss generating functions of the fixed width-21 strip, not the actual singleton's center.

For each model put a_b(y)=[u^b]Σ_K y^K f_K(u). In the following formulas evaluate a finite shift operator at one common value of y (do not change y when replacing b by b+1).

1. **Elapsed share.** At y=s b^−1/8, on residue r=b mod 4 the limit is 1_(r=0) exp(s⁸/4).
2. **Real gap-share branch.** At y=s b^−1/4, project off the two displaced imaginary roots. Write ρ_i(y),ρ_−i(y) for those roots and use the operator Q_y(E)=(E−ρ_i(y)^−1)(E−ρ_−i(y)^−1)/2 with E advancing b. Then Q_y(E)a_b(y) tends to 1_(b even) exp(s⁴/2).
3. **First correction on the fast gap-share branch.** At y=s b^−1/2 put L_r(s)=8s³ cos(πr/2+s²/2). The seven-eighths law supplies the next term:
   
       b^(3/2) (a_(b+2)(y)−a_b(y))
         = L_r(s) + b^−1/2 [(7/8)s L_r(s) + 1_(r even) s⁴] + O(b^−1).

These estimates hold uniformly on compact complex s sets; the first and second limits have errors O(b^−1/8) and O(b^−1/4), respectively.

## Derivation

The finite graph and analytic coefficient decomposition are as in the [joint gap limit](https://github.com/eliottcassidy2000/math/blob/c66a8e08a019ba0f383004794c6c5a0fe619e2a1/research/rule30-gap-share-joint-imaginary-pole-scaling.md). Each simple pole ρ(y) contributes A(y)ρ(y)^−b, with the remainder exponentially small in b uniformly for sufficiently small y. For elapsed share the atom denominator after weighting is a unit 1−y⁸; for gap share it is 1−y⁴. No pole other than the four continuations at u⁴=1 is met on a fixed circle just outside radius one.

For elapsed share, the pinned return calculation gives the scalar denominator 1−u⁴−y⁸u¹⁶+O(y⁹). For ω⁴=1 its zero is therefore ρ_ω(y)=ω(1−y⁸/4+O(y⁹)). The numerator is 1 at each ω, and the other three factors of 1−u⁴ evaluate to product 4 there, so the normalized pole amplitude tends to 1/4. Consequently ρ_ω(s b^−1/8)^−b tends to ω^−r exp(s⁸/4), locally uniformly, with error O(b^−1/8). Summing the four phases proves 1. More generally, for small complex y with b|y|⁹ bounded by a sufficiently small constant, the normalized elapsed-share expression exp(−by⁸/4)a_b(y) differs from 1_(4|b) by O(|y|+b|y|⁹), plus an exponentially small remainder. This includes a region where by⁸ grows.

For the real gap-share roots ω=±1, the [pinned pole data](https://github.com/eliottcassidy2000/math/blob/3e58928be48f7f396d39c141b5f169b2a679f5ad/research/rule30-gap-share-all-laurent-orders-two-poles.md) give ρ_ω(y)=ω(1−y⁴/2+O(y⁵)), with amplitude tending to 1/2. The filter Q_y annihilates both imaginary contributions exactly and tends to the identity on the two real modes. Merely replacing ρ_±i(y) by ±i only suppresses those contributions to finite order and need not give a uniform complex limit at this larger scale. The two surviving phases give 2.

Finally the [seven-eighths phase calculation](https://github.com/eliottcassidy2000/math/blob/d727fa5b9c358d0d1259d1ac492d5b18affd727a/research/weil-rule30-gap-share-seven-eighths-phase-law.md) shows the cubic denominator correction vanishes at i, while the ratio of first numerator correction to leading numerator is 7/8. Thus ρ_i(y)=i−y²/2+O(y⁴) and the normalized amplitude is −2y³(1+(7/8)y+O(y²)). The finite difference multiplies it by −2+O(y²). At y=s b^−1/2 the absence of a cubic pole shift lowers the exponential error to O(1/b); the numerator then supplies exactly (7/8)sL_r(s)/√b. For either real pole the difference multiplier is ρ_ω(y)^−2−1=y⁴+O(y⁵). Its amplitude is 1/2+O(y) and its exponent differs from ω^−b by O(1/b) at this scale. Adding the two real phases yields the second correction s⁴/√b precisely when b is even.

## Replay

The short check uses the local normal-form models 1/(1−u⁴−y⁸u¹⁶) and 1/(1−u²−y⁴) together with the exact imaginary filter for 1+uy²+u². It verifies the normalization and scale at 60 points. These are local-model checks; the finite return graphs supplying their coefficients are pinned above.

```js
let checks=0,max=0;
for(const b0 of [4096,16384,65536])for(let r=0;r<4;r++)for(const s of [-1.1,-.75,0,.75,1.1]){
 const b=b0+r;
 // Exact toy model elapsed coefficients from 1-u^4-y^8*u^16.
 let x=0;
 if(r===0){
  const n=b/4,z=s**8/b;x=1;
  for(let j=1;j<=Math.min(32,Math.floor(n/4));j++){
   let term=z**j;
   for(let k=0;k<j;k++)term*=(n-3*j-k)/(k+1);
   x+=term;
  }
 }
 const El=r===0?Math.exp(s**8/4):0;
 // Real gap model 1-u^2-y^4 with the exact imaginary filter.
 // The reciprocal roots of 1+u*y^2+u^2 have sum -y^2 and product 1.
 const y=s/b**.25,z=y**4;
 const coeff=k=>k%2===0?Math.exp((-k/2-1)*Math.log1p(-z)):0;
 const y0=(coeff(b+2)+y*y*coeff(b+1)+coeff(b))/2;
 const G=r%2===0?Math.exp(s**4/2):0;
 if(Math.abs(x-El)>20/b||Math.abs(y0-G)>8/Math.sqrt(b))throw Error([b,s,x,El,y0,G]);
 max=Math.max(max,Math.abs(x-El),Math.abs(y0-G));checks++;
}
console.log(checks,max);
```
