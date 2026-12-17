# Sixteen runners: exact shape constant by removing one ambient axis

Use fifteen distinct positive primitive moving speeds and threshold 1/16. Assume the lower Lonely Runner cases for at most fourteen moving speeds, as reported in [Allikvere’s fourteen/fifteen-runner preprint](https://arxiv.org/html/2609.02604v2). The Korkine–Zolotarev flag method in its §3 then gives the following explicit remaining target for the sixteen-runner case:
```
log(v₁⋯v₁₅) < 496.613,
```
and consequently it would suffice to force the 93 primes from 17 through 523 into the product of every primitive counterexample. A different prime bank works if its log sum exceeds 483.125. **No such full prime bank is established here.** The result is the product-side reduction.

## The shape improvement

Write M=max(v_i), u_i=v_i/M, and index one maximum by i=1. For H=v^⊥ and its orthogonal projection P, set D=P[-1,1]^15. A centered ellipsoid in H has support quadratic form on H. In the coordinates y₁=−Σ_(i>1)u_i y_i on H, consider the support form
```
q*(y) = Σ_(i>1)(1+u_i)² y_i².
```
This is the projection of a diagonal ellipsoid with zero first ambient axis, but is positive definite on H. It lies in D whenever u_i+u_j+u_i u_j≤1 for i,j>1, i≠j. Indeed, it suffices to check the vertices of the polar slice Σ|y_i|≤1. These are the two-coordinate points from opposing signs. On an edge involving coordinate 1 the bound is equality; on any other edge it is exactly the displayed pair inequality. In particular the condition holds if all nonmaximal u_i≤2/5.

This choice is determinant-optimal throughout that region, even allowing off-diagonal support forms on H. The intersections of the polar slice with the coordinate axes of the y₂,…,y₁₅ chart force every form’s i-th diagonal to be at most (1+u_i)². Hadamard’s determinant inequality then gives the optimum above. The orthonormal volume change from this chart is fixed, with squared factor 1+Σ_(i>1)u_i². Hence in the ellipsoid norm the primitive projected lattice has covolume
```
1 / ( M ∏_(i>1)(1+u_i) ).
```
It follows that the speed-product shape multiplier R = 15 times the geometric mean of the v_i times this covolume satisfies
```
R ≤ r₁₅ := 14^(1/15) (14/15)^13 = 0.4862802505… .
```
Each factor u^(1/15)/(1+u) has its unique maximum at u=1/14. Thus this constant is sharp among normalized shapes (the maximizing shape repeats the fourteen smaller speeds, so distinct speeds give strict inequality). This is a statement about a shape bound, not that the maximizing shape is a counterexample.

For the complementary region u₂>2/5, with descending order, retain the preprint’s weights q(u)=1+2u−u². Put a(u)=q(u)/u^(2/15), w(u)=u²/q(u). Then R²=225/H where H=(Σ w(u_i)) ∏ a(u_i). The derivative of a has sign opposite that of 14u²−13u+1. The smaller root lies between 0.084 and 0.085; this gives a(u)>8/5 globally by comparing that minimum and the endpoint 1. On u≥2/5 the minimum is at an endpoint and is >9/5. Also w is increasing, and w(2/5)=4/41. Therefore
```
H ≥ (49/41)(9/5)(8/5)^13,    R < 0.482 < r₁₅.
```
The same global r₁₅ bound thus holds using a valid ellipsoid in each region.

## Flag arithmetic and prime target

The prefix argument of [§3.3 and §3.4](https://arxiv.org/html/2609.02604v2#S3) depends only on the inclusion of the chosen ellipsoid in D and positive definiteness in H. For n=15 its squared Gram–Schmidt prefix floors are B_i=(i/(8(16−i)))², and with c_i=B_i−B_(i−1) every c_(i+1)/c_i exceeds 4/3. The flag product is
```
K = ∏_(i=1)^14 c_i = 233570089 / 12695029890685690413859209216000000000000.
```
Thus a primitive counterexample satisfies (v₁⋯v₁₅)^(1/15) ≤ K^(−1/2) r₁₅/15. The exact squared bound is rational:
```
(v₁⋯v₁₅)² < K^(−15) · 14^392 / 15^420.
```
Taking t=1/d immediately forces some speed divisible by each d=2,…,16, so the speed product is divisible by 720720. The product of this integer and the 92 primes from 17 through 521 falls just short of the bound; adding 523 crosses it. No asymptotic estimate or rounding is needed for that comparison.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let A=1n,B=1n,C=[];
for(let i=1n;i<=14n;i++){
 const n=i*i*64n*(17n-i)**2n-(i-1n)**2n*64n*(16n-i)**2n;
 const d=64n**2n*(16n-i)**2n*(17n-i)**2n;
 C.push([n,d]);A*=n;B*=d;const g=gcd(A,B);A/=g;B/=g;
}
if(C.slice(1).some(([n,d],i)=>3n*n*C[i][1]<=4n*d*C[i][0]))throw Error("flag ratios");
const num=B**15n*14n**392n,den=A**15n*15n**420n;
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>1};
let P=720720n,k=0;
for(let p=17;p<=523;p++)if(prime(p)){
 P*=BigInt(p);k++;
 if((P*P*den>num)!==(p===523))throw Error("prime threshold");
}
if(k!==93)throw Error("number of gates");
// Rational lower estimates for the non-skew shape:
const qnum=(n,d)=>d*d+2n*n*d-n*n;
if(qnum(84n,1000n)**15n*1000n**2n*5n**15n<=
   8n**15n*1000n**30n*85n**2n)throw Error("global a lower bound");
if(qnum(2n,5n)**15n*25n*5n**15n<=9n**15n*5n**30n*4n)throw Error("large a lower bound");
const hN=49n*9n*8n**13n,hD=41n*5n**14n;
if(225n*250n**2n*hD>=121n**2n*hN)throw Error("far shape bound");
if(121n**30n*15n**390n>=250n**30n*14n**392n)throw Error("shape comparison");
```

The three archive moves are: [marked K4/lattice comparisons](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggest keeping the actual determinant after dropping a coordinate; [the runner endpoint chart](https://github.com/eliottcassidy2000/math/blob/ae42f1c05f95a62efee128b494545f6a6329ef16/07-reflections/lonely-runner-shape-questions-s379.md) suggests fixing the named extremal speed before ranking the other coordinates; and [the anisotropic three-ledger comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c7fb2e8f9134c314214eeb20be5c1c62e37bb5c9/research/erh-anisotropic-three-ledger-hexagonal-one-collision-vector.md) suggests optimizing with that extremal mark retained rather than replacing it by a symmetric estimate. The modular clearance side remains open.
