# What survives Benford mixing at first order

[Riemann's nonbinary-radix result](riemann_mersenne_mantissa_radix_mixing_benford_20261212.md) shows that the log phase of prime-degree Mersenne padding approaches the uniform law when B is not a power of two. In any such fixed integer radix, the **unrounded phase retains an exact first-order profile at scale 1/log Y**, uniformly over the class of all 1-Lipschitz readers. This gives a sharp scale instead of an interval discrepancy upper bound.

Write theta_p=log_B(2^p−1) modulo one and let rho_Y be the law of the sum of theta_p for independent active primes p, each with probability 1/p, through Y except for a fixed finite omission set (including 2). If mu,nu are two old phase laws, write D=mu−nu. For every nonzero integer k define
```
C(k) = lim_(Y→∞) log Y * product_(p fresh ≤Y) [1−1/p + e(k theta_p)/p].
```
These limits exist and are nonzero by the fixed-frequency argument in the cited note. Equivalently, C(k) is e^(−gamma) times the prime-product correction for the finitely excluded factors, times the convergent ordered product of 1+e(k theta_p)/(p−1). The prime ordering is part of the definition.

## A bound that works for all frequencies

In the prime exponential-sum estimate from that note, take X0=C_B(2+|k|)^A with a sufficiently large constant exponent A depending on B. For X>=X0 the Dirichlet denominator stays between powers X^delta and X^(1/2), by the same two-logarithm lower bound. Partial summation gives a total O_B(1) bound on the angular tail above X0, including the O_B(|k| 2^(-p)) replacement of theta_p by p log_B 2. The early primes cost at most log log X0+O_B(1). Consequently
```
(log Y) |rhohat_Y(k)| <= C_B log(2+|k|)
```
for every Y>=3 and every nonzero k. If Y<X0, the same bound follows from |rhohat_Y(k)|<=1. This polynomial-in-k choice of the splitting point is the difference from bounding all low harmonics by the same log log Y factor.

## Uniform first-order limit and optimal detector class

Let L_D be the functional on periodic Lipschitz functions defined by the Fourier series with coefficients C(k) Dhat(k) at k≠0 and zero at k=0 (pair opposite Fourier indices when evaluating a test function). The series defines a continuous functional on H^1. Indeed the bound above grows only logarithmically in k. Parseval on the derivative and Cauchy–Schwarz give, uniformly for 1-Lipschitz f, a bound by
```
C_B [sum_(|k|>K) log²(2+|k|)/k²]^(1/2)
```
on both normalized tails, from the finite-Y phase law and from L_D. Truncate, take the limit in the finitely many harmonics, and then increase K. This proves
```
sup_(Lip(f)<=1) | log Y ∫ f d(D*rho_Y) − L_D(f) | → 0.
```
It follows that the circle Wasserstein distance W_1(mu*rho_Y,nu*rho_Y) is asymptotic to ||L_D||_(Lip*)/log Y when D≠0. The constant is finite and strictly positive: some nonzero harmonic detects D, its multiplier C(k) is nonzero, and an appropriately phased sine/cosine is itself a Lipschitz witness. The same theorem applies to comparing an old law with the uniform law. Harmonic phase readers thus detect the old difference at exact order 1/log Y, even though any fixed rounded mantissa law converges to the common Benford law. This is not a claim about the total variation of the exact unrounded laws or a sharp digit cutoff.

For 105 and 5607 the old phase laws in base ten are distinct, since distinct odd denominators have distinct exact log phases modulo one in base ten. The first harmonic is already numerically large. At Y=999,999 the first three *scaled* absolute discrepancies are approximately 0.86798, 0.62200, 0.43362. This is a finite numerical illustration, not how the nonzero limiting norm is proved.

## Finite numerical replay
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function old(M){const H=new Map;let d=1,n=0;do{d=2*d%M;n++;const g=gcd(M,d-1);H.set(g,(H.get(g)||0)+1);}while(d!==1);return [H,n];}
function Hhat([H,n],k,B){let re=0,im=0;for(const [x,c] of H){const a=2*Math.PI*k*Math.log(x)/Math.log(B);re+=c*Math.cos(a)/n;im+=c*Math.sin(a)/n;}return [re,im];}
const X=old(105),Z=old(5607),B=10,limit=1000000,sieve=new Uint8Array(limit+1),out=[];
for(let p=2;p*p<=limit;p++)if(!sieve[p])for(let j=p*p;j<=limit;j+=p)sieve[j]=1;
for(const k of [1,2,3]){
 const [a,b]=Hhat(X,k,B),[c,d]=Hhat(Z,k,B);
 const oldSize=Math.hypot(a-c,b-d);
 let logAbs=0,phase=0,keep=0,results=[];
 for(let p=3;p<=limit;p+=2){
  if(!sieve[p]&&X[1]%p&&Z[1]%p){const t=2*Math.PI*k*(p*Math.log(2)+Math.log1p(-(2**(-p))))/Math.log(B),u=1+(Math.cos(t)-1)/p,v=Math.sin(t)/p;
   logAbs+=Math.log(Math.hypot(u,v));phase+=Math.atan2(v,u);keep++;
  }
  if([999,9999,99999,999999].includes(p))results.push([p,keep,Math.exp(logAbs)*Math.log(p)*oldSize,phase]);
 }
 out.push({k,base10OldModeModulus:oldSize,results});
}
console.log(out);
```
