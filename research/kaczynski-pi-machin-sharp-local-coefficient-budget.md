# Sharp local-moment coefficient budget for Machin π identities

This improves [the marked 189-cancellation Machin construction](https://github.com/eliottcassidy2000/math/commit/d3b658415a3899756726f8c9bb7c28c3a136bc70) motivated by the π 6/7 problem and the Barez Padé papers. The global rational approximation quality needed for a digit-exclusion proof remains open, but the simultaneous finite-place cancellation can be priced almost entirely independently of the number of primes.

**Theorem.** Let M>1 be odd, factor it as ∏ p^e, and set H=max_(p^e||M) p^e. There is an exact Machin identity
    π/4=Σ_i c_i atan(u_i)
with positive integer coefficients c_i of total H, rational arguments having denominator coprime to M, and
    Σ_i c_i u_i^(2k+1) = 0 mod M     for every k>=0.
Arguments can all be made small: arbitrarily close to tan(π/(4H)) on the principal real branch. If the largest supported prime power H is at an inert Gaussian prime p=3 mod4, this coefficient budget is **sharp**, even allowing signed integer coefficients and arbitrary p-integral rational arguments. For other banks H is still an unconditional upper bound, and the lower bound applies to each inert prime-power component.

Thus the M=189 bank needs total coefficient only 27, not 189. This is a local height-control resource theorem, not a proof that a near-optimal π approximant belongs to the required denominator grid.

## Sharp inert lower bound

Fix p^e||M, p=3 mod4. Suppose an identity with integer coefficients (possibly signed) and p-integral rational arguments satisfies the odd-moment vanishing modulo p^e. It suffices to require the (p−1)/2 moments of exponents p^(e−1)(2r+1), 0<=r<(p−1)/2. Group the arguments by their nonzero residues modulo p up to sign. The signed coefficient sum of each group is d_j. If two p-adic units are congruent up to sign mod p, their p^(e−1)-th powers are congruent up to that sign mod p^e (binomial lifting). Arguments divisible by p disappear to depth e. Consequently the vanishing moments are

    Σ_j d_j T_j (T_j²)^r =0 mod p^e,

where T_j are the corresponding unit powers and the distinct T_j² are distinct mod p. The Vandermonde matrix is invertible over Z/p^e, so every d_j is divisible by p^e.

If Σ|c_i|<p^e, every d_j must therefore be zero as an integer. But the exact π/4 identity implies the Cayley relation
    ∏_i [(1+i u_i)/(1−i u_i)]^{c_i}=i.
At the inert prime both numerator and denominator are units for all p-integral u_i. Reducing modulo p in F_(p²), the paired classes with opposite sign have reciprocal Cayley values and cancel by d_j=0, while the zero class contributes 1. The relation would give 1=i, contradiction. This proves the lower bound. Split primes permit singular Cayley factors; no lower bound is silently asserted there.

## Simultaneous CRT coefficient packing with total H

Choose positive integer weights c_i summing to H, with c_1=1, whose subset sums cover [0,H]. Binary weights capped by the remaining last weight suffice: start 1, then repeatedly take min(1+previous total, remaining). For each prime power q=p^e||M choose a subset of weights summing to q. Assign a local sign σ_q∈{−1,+1} so σ_q q=1 mod4, and set the desired argument class r_(i,q) equal to σ_q on chosen weights and zero on unchosen weights.

For each argument except the distinguished weight-one argument, choose a rational with denominator coprime to M and exactly these local residue classes, using CRT. They can independently be chosen arbitrarily close to the real number tan(π/(4H)) by taking sufficiently large positive denominators 1 mod M and the nearest eligible numerator. Let the product of their marked Gaussian powers be A+iB after clearing denominators, and put u_1=(A−B)/(A+B). Its arctangent is exactly π/4 minus the other weighted arctangents on the chosen real branch (all arguments near the indicated positive value).

At each q all 0,±1 argument classes have unit Gaussian norm. Their local Cayley factors are respectively 1,i,−i. The sum of prescribed signed weights is σ_q q=1 mod4. Thus the already chosen powers have Cayley factor i^(1−r_(1,q)), and the dependent final argument has Cayley i^r_(1,q). Its denominator is a unit modulo q: the Gaussian direction before correction is one of the real or diagonal axes specified by r_(1,q)∈{0,±1}, and its A+B coordinate is nonzero. Directly, the prescribed final residue equals (A−B)/(A+B) mod q. Hence all arguments, including the dependent one, meet their assigned local classes.

For odd m, u_i^m=r_(i,q) mod q, so the cancellation is Σc_i r_(i,q)=σ_q q=0 mod q. CRT finishes. There are at most 1+floor(log_2 H) weights (a repeated local pattern may be grouped into one coefficient). No product-sized coefficient is necessary.

## Actual rational approximation, bank 189

For H=27 use weights (1,2,4,8,12). At 27 choose all with residues −1; at 7 choose weights 1,2,4 with residues −1. The matching local patterns group into coefficients 1,6,20 with prescribed arguments −1 mod189 for the first two weights and 161 mod189 for the third. Choose the two fixed arguments

    a=188/6427, b=161/5482,
    A+iB=(6427+188i)^6 (5482+161i)^20,
    v=(A−B)/(A+B).

Thus π/4=6 atan a+20 atan b+atan v; v≈0.02273446 and all three positive arguments are <1/30. Their angle sum is on the principal branch since 26/30<π/2 and the exact Gaussian check gives A>B>0. The coefficient total 27 is sharp at 3^3 by the lower theorem.

Truncate each Taylor series after 14 terms. Alternating-series bounds give absolute error for π <108/(29·30^29)<5.43·10^(−43). Exact reduced denominator bit length is 9468, versus 38650 bits in the earlier 189-coefficient example at 14 terms, and is coprime to 189. This is a substantial local-height improvement, but still very far from q^(−2) quality or the anti-periodic denominator condition for the digit proof.

Replay:
```js
const gcd=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b){let t=a%b;a=b;b=t}return a};
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c],
pow=(z,n)=>{let r=[1n,0n];while(n){if(n&1)r=mul(r,z);n>>=1;z=mul(z,z)}return r};
let [A,B]=mul(pow([6427n,188n],6),pow([5482n,161n],20));
if(!(A>B&&B>0n))throw Error("branch");
let u=A-B,v=A+B,g=gcd(u,v);u/=g;v/=g;
if((u+v)%189n||gcd(v,189n)!==1n||30n*u>=v||
   30n*188n>=6427n||30n*161n>=5482n)throw Error("local/real");
function add([a,b],[c,d]){let n=a*d+c*b,m=b*d,g=gcd(n,m);return[n/g,m/g]}
function arctan(n,d,l){let a=[0n,1n];for(let i=0;i<l;i++){
 let e=BigInt(2*i+1);a=add(a,[(i%2?-1n:1n)*n**e,e*d**e])}return a}
let x=[0n,1n];for(let [c,n,d]of [[6n,188n,6427n],[20n,161n,5482n],[1n,u,v]]){
 let a=arctan(n,d,14);x=add(x,[c*a[0],a[1]])}
let gg=gcd(4n*x[0],x[1]),den=x[1]/gg;
if(den.toString(2).length!==9468||gcd(den,189n)!==1n)throw Error("denominator");
```

## Carry the cancellation into Padé, not just monomials

For every fixed regular odd rational function R(z)=z A(z²)/B(z²) with coefficients integral at a prime p|M and denominator B(0),B(1) units there, the same construction gives
    Σ_i c_i R(u_i)=0 mod p^e.
Indeed R reduces at the three prescribed classes to 0,R(1),−R(1), respectively. Thus the local bank survives a shared odd Padé observer with these unit conditions. If the approximant has a common scalar denominator p^e, apply the condition to the regular part before dividing. A real height estimate and the local unit check on the actual Padé denominator are additional requirements. This is an actionable next test for the Barez weighted Padé strategy, not a claim that arbitrary Padé denominators are automatically compatible.

## Archive references

- [First-25 prime π 840 clock](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/first25_prime_pi_840_clock_20261204/README.md) distinguishes Gaussian split/inert packets from other prime classifications. The lower certificate genuinely uses the inert Cayley field and the exact marked angle.
- [Khinchin–Duffin–Schaeffer divisor clocks and rational edges](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/07-reflections/khinchin-duffin-schaeffer-rational-edge-berggren-lcm-synthesis-20260824.md) separates coprime denominator packets from joint measures. Here separate prime-power congruences are satisfied in one physical argument by CRT, not by a product-sized coefficient count.
- [Divisor staircases and Zeckendorf read packing](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/fermat-divisor-staircase-origin-erasure-zeckendorf-sandwich.md) motivates a complete weight register with named local support. Here the same binary weights encode every prime-power demand, and the distinguished weight-one entry is reconstructed by exact angle closure.

The missing route to the 6/7 conjecture is still a global approximation of π with sufficiently low height and suitable actual denominator or late digit extraction. The local coefficient bank is now sharp in the inert case and composes with regular odd rational observers.
