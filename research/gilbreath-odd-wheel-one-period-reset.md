# One wheel period suffices for an arbitrary Gilbreath reset

[Shannon's affine-periodicity proof](https://github.com/eliottcassidy2000/math/blob/ccee3dd018c099388f5c2b25eafb0ecf2c0cb9ae/research/gilbreath-any-fixed-wheel-eventual-periodic-defect-law.md) resets any starting label/gap residue pair to any target in D(D−1) rising steps. In the same unit-scale model, **one period D suffices on every odd wheel D≥9**, at every entrance phase. On D=3,5,7 the least positive whole-period reset is two periods. Thus the bounded spread for the normalized min-plus vector can be D rather than D(D−1) for all D≥9, and the same holds for the price variation incurred by imposing a terminal state beyond the reset length. This is a congruence-wheel result, not a bound on actual prime gaps or a proof of Gilbreath.

## Complete quadratics in the two endpoint coordinates

Use Shannon's endpoint change from the all-minus path. At step j, with clock t=s+j, choosing plus instead contributes (2t,2t(L−j+1)) mod D. For L=D, choose the signs independently with probability one half. For a nontrivial character exp(2πi(A g+B x)/D), pass to its true conductor d=D/gcd(D,A,B)>1. The dual polynomial on the D steps is, modulo d,

    f(t)=−2B' t² + 2(A'+(s+1)B')t,

where (A',B',d) are jointly primitive. The clock covers the whole mod-d period exactly D/d times. The modulus of the endpoint Fourier coefficient is the product of |cos(π f(t)/d)|.

For any primitive pair of coefficients of a quadratic at odd d, the normalized complete exponential sum has modulus at most d^(−1/2). In fact let g be the gcd of the quadratic coefficient and d. If g>1, translating by d/g keeps the quadratic term fixed in the exponential sum, but the linear coefficient is coprime to g by primitivity, so the sum is zero. If g=1, square the absolute value and group pairs by their displacement h. The sum over the base point vanishes unless 2ah=0 mod d, hence unless h=0, giving absolute value sqrt(d). This handles composite conductors without a factorization assumption.

Now |cos(πx)|≤exp(−(1−cos(2πx))/4). The normalized average cosine is at most 1/sqrt(d)≤1/sqrt(3), so each of the D²−1 nontrivial endpoint characters contributes modulus at most exp(−cD), where c=(1−1/sqrt(3))/4. By finite Fourier inversion, every endpoint probability is at least

    D^(−2) [1 − (D²−1) exp(−cD)].

It is positive for D≥85 (already c·85>2 log 85, and the difference grows thereafter). Thus all endpoints occur from every start; the all-minus baseline only translates their probabilities. For D<85 use the exact subset-sum replay below. This proof also gives a pointwise error bound from the uniform endpoint law; it does not say the signs are equidistributed conditionally on few composite labels.

## Consequences for weighted transfers

Restart Shannon's min-plus argument with L=D (L=2D for the three small wheels). At time t≥L, min and max finite prices differ by at most L, since each target can be reached with at most L newly charged bad labels from a cheapest state at t−L. The number of possible normalized vectors with the phase is bounded by D(L+1)^(D²), using the smaller L. A concrete bridge can also be recovered in O(D³) elementary state operations, keeping a predecessor for the two updates from each marked state at each step. No primality calls enter.

## Exact small-wheel replay

This tests every entrance phase. The only odd D from 3 to 83 needing two periods are 3,5,7.

```js
let out=[];
for(let D=3;D<85;D+=2){
 const reach=m=>{
 const L=m*D, N=D*D, cur=new Uint8Array(N);cur[0]=1;let cnt=1;
 // One complete clock period can be rotated: translation in phase shears
 // both endpoint coordinates and adds the same fixed term per choice;
 // use every starting phase explicitly rather than assuming symmetry.
 for(let start=0;start<D;start++){
  cur.fill(0);cur[0]=1;cnt=1;
  for(let step=1;step<=L;step++){
   const t=(start+step)%D,a=2*t%D,b=a*(L-step+1)%D;
   if(!a&&!b)continue;
   const snap=cur.slice();
   for(let g=0;g<D;g++)for(let x=0;x<D;x++)if(snap[g*D+x]){
    const j=((g+a)%D)*D+(x+b)%D;if(!cur[j]){cur[j]=1;cnt++;}
   }
   if(cnt===N)break;
  }
  if(cnt!==N)return false;
 }
 return true;
 };
 let m=1;while(!reach(m))m++;
 out.push([D,m]);
}
console.log(out);
```
