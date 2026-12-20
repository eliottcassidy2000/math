# The first harmonic of the fair near-balance phase is nonzero

[Gauss's Fourier formula](https://github.com/eliottcassidy2000/math/blob/b4f80bf0e5f6791be6e1390e9a8810930e13a0c9/research/gauss-erdos-omission-logperiodic-seam-spectrum-count.md) expresses the first harmonic in terms of the post-switch ratio T. [Hadamard](https://github.com/eliottcassidy2000/math/blob/4a12b45cff592dc55dcc20857ca8f074fdc4d3bc/research/hadamard-erdos-fair-near-balance-log-phase-oscillates.md) and [Shannon](https://github.com/eliottcassidy2000/math/blob/9ad3ccc30e4204ab0941e30ca3ead9f28a598147/research/shannon-erdos-fair-near-balance-phase-is-nonconstant.md) each prove the phase oscillates. This certificate goes further: the real part of the weighted first complex moment itself is >0.84, so frequency one already detects the oscillation. In particular there is no shorter period obtained by dividing the logarithmic unit by a positive integer.

Put d=log(2)/log(3/2), b=2π/log(3/2), and f(t)=t^(-d)cos(b log t). The fair stationary law is supported in the invariant polygon t∈[0,3/2], s∈[0,1], t+s≥1/6. Use its five homogeneous vertex rows (u,v,w) as below. Conditional on the latest 17 fair letters, the possible post-switch ratio v/[4(u+w)] is trapped between the smallest and largest of the five vertex images, since a linear fractional function with positive denominator on a polygon has extrema at vertices. This bounds the stationary answer without estimating the mixing rate or sampling the stationary process.

Round each enclosing interval out to [l/4096,u/4096] and use j=floor((l+u)/2). On that interval |f'|≤16(l/4096)^(-d-1), since sqrt(d²+b²)<16. The replay below computes the sum of lower enclosures for f(j/4096) and the sum of outward bounds on the derivative loss. Dividing their difference by 2^17 gives >0.8492.

## Fixed-point replay

All integer operations in the following JavaScript use BigInt, with divisions rounding toward zero. In the two evaluations F and D the analytic approximation error is <10^(-9), included outward before summing. To check the error budget: the grid arguments lie in [409/4096,3/2]. Log arguments are halved or doubled into [1,2]; the atanh series has |z|≤1/3, so its 40-term tail is <10^(-37). Machin's alternating series has |z|≤1/5 and a still smaller tail. Each multiplication/division truncation is at most 10^(-24) in scale units. For the logarithm and arctangent recurrences the geometric factors are at most 1/9 and 1/25; even allowing 10^(-20) for each resulting constant or log, the d and b errors are <10^(-17) by log(3/2)>0.4. The exponential uses |x|<7 and a remainder bounded by e^7·7^91/91!; its accumulated arithmetic errors are bounded by 90e^7 multiples of 10^(-24), since propagation of a term error over r updates is at most 7^r/r!. The cosine is evaluated after reduction to |x|≤π+10^(-14); the reduction uses at most six periods, and the alternating remainder and propagated arithmetic errors are smaller than the corresponding exponential estimates. Combining these generous bounds keeps the errors in F,D below 10^(-9). The outward final loss uses u−j≥j−l.

```js
const Q=10n**24n;
const mul=(x,y)=>x*y/Q;
const ratio=(p,q)=>p*Q/q;
const logSmall=y=>{const z=ratio(y-Q,y+Q),zz=mul(z,z);let term=z,sum=0n;for(let i=0;i<40;i++){sum+=term/BigInt(2*i+1);term=mul(term,zz);}return 2n*sum;};
const ln2=logSmall(2n*Q);
const log=y=>{let k=0n;while(y<Q){y*=2n;k--;}while(y>2n*Q){y/=2n;k++;}return logSmall(y)+k*ln2;};
const arc=q=>{let z=Q/q,z2=mul(z,z),s=0n;for(let i=0;i<40;i++){s+=z/BigInt(2*i+1);z=-mul(z,z2);}return s;};
const pi=16n*arc(5n)-4n*arc(239n),a=log(3n*Q/2n),d=ratio(ln2,a),b=ratio(2n*pi,a);
const ex=x=>{let s=Q,t=Q;for(let i=1;i<=90;i++){t=mul(t,x)/BigInt(i);s+=t;}return s;};
const cs=x=>{x%=2n*pi;if(x>pi)x-=2n*pi;if(x< -pi)x+=2n*pi;const x2=mul(x,x);let t=Q,s=Q;for(let i=1;i<=40;i++){t=-mul(t,x2)/BigInt((2*i)*(2*i-1));s+=t;}return s;};
let fc={},ec={};const F=j=>fc[j]??(fc[j]=mul(ex(-mul(d,log(j*Q/4096n))),cs(mul(b,log(j*Q/4096n)))));const D=j=>ec[j]??(ec[j]=16n*ex(-mul(d+Q,log(j*Q/4096n))));
const A=([u,v,w])=>[4n*u,6n*v,v],B=([u,v,w])=>[v,4n*(u+w),4n*u];let S=0n,E=0n,C=0n;
function rec(V,n){if(n){rec(V.map(A),n-1);rec(V.map(B),n-1);return;}let l=9999n,u=0n;for(let [a,b,c] of V){let p=b*4096n,q=4n*(a+c);let x=p/q,y=(p+q-1n)/q;if(x<l)l=x;if(y>u)u=y;}let j=(l+u)/2n;S+=F(j)-Q/10n**9n;E+=(D(l)+Q/10n**9n)*(u-j)/4096n+1n;C++;}
rec([[0n,6n,1n],[1n,6n,0n],[3n,2n,0n],[3n,2n,2n],[0n,1n,1n]],17);
// S=237211326796395263314635375541
// E=125892814288833764386175340599
if (C!==131072n || 100n*(S-E)<=84n*C*Q) throw Error("certificate failed");
```

In Gauss's formula the harmonic is the nonzero complex moment divided by a nonzero complex constant; no claim about its real part *after* division is needed. This is the fair-prefix phase only, not the separately weighted carry phase or an unrestricted Erdős statement.

Archive connection: [Euler's effective phase law](https://github.com/eliottcassidy2000/math/blob/85fdab187f2609aa243ff8293fe0c3a64906b9fc/research/euler-omission-near-balance-effective-phase-law.md) supplies asymptotic quantitative convergence; this proof instead uses a finite covering of all possible ancestors, as in the [atlas's finite-precision scale calibration](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The distinction matters: no finite mixing estimate enters the numerical sign.
