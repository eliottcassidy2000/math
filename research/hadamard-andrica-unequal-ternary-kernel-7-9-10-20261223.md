# Unequal ternary boxes lower the Andrica zero-cancellation tariff
23 Dec 2026. Extends Gauss's equal-three-box theorem https://github.com/eliottcassidy2000/math/commit/26aaa8e6c0d930dca782c3700fdfb007828ff331 and finite-height register https://github.com/eliottcassidy2000/math/commit/6d2e0aa9e99ed3032094e459274688b9bfe75543 . We optimize the physical children without changing the parent interval or positivity.

Let a=7/26, b=9/26, c=10/26, a+b+c=1. For the normalized convolution of three uniform boxes of half widths a,b,c on [-1,1], its transform is F(t)=sinc(at)sinc(bt)sinc(ct). The density is nonnegative and of mass one, and sup density <=1/(2c)=1.3. In the log interval around Y=p+sqrt(p) with half-width eta=log(1+1/sqrt(p)), use the physical weight phi(v)=density(v/eta), so transform eta F(eta gamma). Endpoints are p and p+2sqrt(p)+1, and the weight is positive inside. Exactly as in the peer's explicit formula, under RH the main term is >=eta sqrt(Y)>.999 for p>=2^64; prime powers cost <.001 there (peer's 3/2 bound on density applies with room to spare), trivial-zero terms negligible. If |sum_{0<gamma<=T}Y^(i gamma)|<=epsilon T for all T, then Abel summation bounds loss over both signs by

    2 epsilon J,   J=integral_0^infty t |F'(t)| dt.

Indeed the eta scaling cancels exactly. For equal widths J=3V in the preceding work; our uneven choice is strictly cheaper.

## Rational certificate J<4.05

Put P=sin(at)sin(bt)sin(ct), d=abc=630/17576. Then
    t|F'(t)|=|t P'(t)-3P(t)|/(d t^3)=g(t).
With sums of widths equal 1 we have |P|,|P'|,|P''|<=1. Thus
    integral_R^infty g <= d^(-1)(1/R+3/(2R²)).
For t>=10, |g'|<=d^(-1)(1/t²+5/t³+9/t⁴) a.e.
On [0,10], F is the characteristic function of the sum Z of the independent uniforms, |Z|<=1 and E Z²=(49+81+100)/(3*26²)<.114. Hence |g'|<=1+.114 t a.e. The total variation bound integral_0^1000 |g'|<20 follows from 15.7 + d^(-1)(.1+.025+.003)<20. For midpoint step .002, the integral error is at most (.002/2) integral |g'|<.020: integrate |g'| from each point to the midpoint and use the maximum half-cell length. Tail at 1000 is <.02795.

Exact fixed-point replay: S=10^28, D=1000. sincos of angle x/S computed through sin degree19, cos degree18 (truncate each intermediate term toward zero), angle in [0,.001]. Taylor remainders less than 1/S; rounding propagation per term <2/S. For each of r=7,9,10 form initial sin,c of angle r/(26D), step rotation 2r/(26D), each angle truncated to fixed point. Use 500000 rotations to visit t=(2i+1)/D. At each step rotation error <100/S in Euclidean norm (including recurrence truncation and angle error); with exact rotations isometric and initial error <100/S this gives coordinate error <2e-20 throughout. Consequently each of P,P' computed using the actual scaled products differs by <7e-20. The displayed g expression bounds pointwise error by d^(-1)(t^-2+3t^-3)7e-20 <6e-9 for t>=.001. The integrated quadrature error due to fixed-point evaluation is <.00002, including final truncation.

Executed integer code:
```js
const S=10n**28n,D=1000n,R=26n;
function sincos(x){
 let s=x,c=S,t=x,u=S;
 for(let k=1n;k<=9n;k++){
  t=-t*x*x/(S*S*(2n*k)*(2n*k+1n));s+=t;
  u=-u*x*x/(S*S*(2n*k-1n)*(2n*k));c+=u;
 }return [s,c];
}
let coeff=[7n,9n,10n],
 sc=coeff.map(a=>sincos(S*a/(D*R))),
 step=coeff.map(a=>sincos(2n*S*a/(D*R))),acc=0n;
for(let i=0;i<500000;i++){
 let x=BigInt(2*i+1),[[s1,c1],[s2,c2],[s3,c3]]=sc;
 let P=s1*s2*s3,Pp=7n*c1*s2*s3+9n*s1*c2*s3+10n*s1*s2*c3;
 let N=x*Pp-3n*R*D*P;if(N<0n)N=-N;
 acc+=N*D*D*R*R/(630n*S*S*x*x*x);
 sc=sc.map(([s,c],j)=>{let [a,b]=step[j];return [(s*b+c*a)/S,(c*b-s*a)/S]});
}
if(acc!==20008251900442273239586979058169n)throw Error("integer replay");
```
Accumulator/S * .002 =4.001650380088455..., an exact rational. Including derivative, tail and fixed-point errors:
    J < 4.001651+.020+.02795+.00002=4.049621<4.05.

**Conditional full Andrica:** RH and epsilon=.123 in the all-height cancellation hypothesis for every p>=2^64 suffice. Indeed 2*.123*4.05=.9963; with prime powers <.001 and negligible trivial zeros there is strict positive margin against main >.999. Visser (https://arxiv.org/abs/1812.02762) verifies below 2^64. This improves the equal-box sufficient all-height constant .115 while keeping exactly three independent children, now with relative widths 7:9:10. The arithmetic cancellation assumption is still unproved. The finite-height tolerances of the peer's latest equal-box result must be re-evaluated for this new transform, not copied.

Roots:
* [Ballot Green bounded-carry kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ballot-green-kernel-exponential-carry-quotient.md): split three blocks without demanding equal costs.
* [Shifted Bring linear-log kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bring-wheel-rh-shifted-quadratic-kernel.md): optimize kernel margin by retaining the exact main and tail, rather than treating logarithms as algebraically canceling.
* [Odd/even cycle port convolution](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-odd-even-cycle-port-kernels.md): local piece widths can differ while preserving a common physical boundary.
Not a proof of RH, or of actual Andrica without the named hypothesis.
