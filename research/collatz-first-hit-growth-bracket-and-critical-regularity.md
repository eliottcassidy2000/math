# A two-sided exact-time Collatz growth bracket and an obstruction at 4/3

For every fixed congruence class C of positive integers, let A_C(n) count first hits of 1 at shortcut time n. There are positive constants depending on C such that, for all sufficiently large n,
```
const_C · (1.33273)^n  <=  A_C(n)  <=  const · (1.33408)^n.
```
The exponential base is not identified. These are bounds on the certified inverse basin, not on unresolved orbits. Compare [Applegate–Lagarias, Density Bounds for the 3x+1 Problem, Theorem 1.1](https://websites.umich.edu/~lagarias/doc/applegateI.pdf) for classical inverse-tree bounds, and [Euler's one-sided certificate](https://github.com/eliottcassidy2000/math/blob/06560c9ba74af46d7c27639fc4f8cc6be5a0f49d/research/euler-collatz-first-hit-13324-certificate.md) for the local weight method used here. No claim of literature priority is needed.

## Why the checks prove the bracket

For odd units y modulo 3, the accelerated inverse branch of cost a>=1 is (2^a y-1)/3. Keep it only when integral and a unit modulo 3. A weight w modulo 3^k needs all three lifts of each unit modulo 3^(k+1). With discount x=1/lambda, write B_x w for the sum of discounted weights of the kept children.

For the upper bound we check B_x w<=w with all inverse exponents included. The code checks exponents up to 54 plus a valid tail: bound every later weight by the maximum weight and allow every exponent. The sum of that geometric tail is x^55/(1-x). On every inverse history, multiply weights by the discount at its exact accumulated cost. The sum on each fixed-time antichain is at most the weight of the root; allowing repetitions in the abstract history as at 1 does not invalidate the upper bound. In particular there are O(lambda^t) positive odd unit anchors of first-hit time t. Each anchor contributes at most n-t+1 original seeds of first hit n (strip initial doublings, optionally preceded in reverse by one odd multiple of 3). Summing gives O(lambda^n), not an extra factor of n.

For the lower bound we check B_x w>=w with only exponents up to 54, from an odd unit anchor outside the cycle, say 5. Stopping each inverse branch at the first total cost at least B produces an antichain of distinct anchors at costs B through B+53. Its normalized mass is at least the root weight; hence it has Omega(lambda^B) members. Apply the [exact-time congruence repair](https://github.com/eliottcassidy2000/math/blob/d42318462a1bfcc6d07707e2fccd9e32a20b5ff0/research/euler-collatz-exponential-first-hit-full-congruences.md) with a fixed amount of slack as its proof specifies. Heights of stopped anchors tend uniformly to infinity: each fixed certified integer has a fixed first-hit time and cannot appear at arbitrarily large B. Thus positivity of the repair holds, and the repair output decodes the named anchor, so there is no loss in the exponent. Alternatively use the [constant-multiplicity census comparison](https://github.com/eliottcassidy2000/math/blob/9cb1ba31575b1467c316f4ff8d93d1a7f98a8c46/research/collatz-exact-time-congruence-fibers-compare-full-census.md) once the lower bound is established for the unrestricted count.

## At the critical discount, no locally constant or Lipschitz weight can close the bracket

Take x=3/4. Work on Z_3^× with normalized Haar measure and extend a weight w by zero on the nonunits to obtain w0 on Z_3. Put
```
F(y) = w0((y-1)/3) if y=1 mod 3, and 0 otherwise.
U f(y)=f(2y).
B_x w = sum_(a>=1) x^a U^a F.
```
The average of F is exactly one third of the average of w, and U preserves measure. Consequently B_(3/4) preserves that average. A one-sided inequality for continuous w must therefore be equality everywhere; this uses the actual full tail (an upper cut with extra tail is stronger, and a lower truncated sum is smaller). The exact equation inverts the clock:
```
F = ((4/3) U^{-1}-1)w.
```
If w descends mod 3^k, then the right side does too, so w0 descends mod 3^(k-1) by restricting y=1+3z. Iterate down to level zero, impossible for positive w with w0=0 off the units.

In fact equality forces genuine roughness. Write w_j for the difference of conditional expectations at precisions 3^j and 3^(j-1) on the units, and similarly for F. For j>=2, F_j is supported in the plus class y=1 mod 3. Projection commutes with U, so on the minus class
```
w_j(y) = (4/3) w_j(y/2).
```
On the plus class, substitute this relation into F_j: there it equals (16/9) w_j(y/4)-w_j(y). The norm of the plus part of w_j, taken in the full normalized unit space, is exactly (3/5)||w_j||_2, because division by two identifies the two shores measure-preservingly. Hence
```
||F_j||_2 <= (25/9)(3/5) ||w_j||_2 = (5/3)||w_j||_2.
```
For j>=3, the affine chart y=1+3z gives ||F_j||_2=||w_(j-1)||_2/sqrt(3): the plus shore has half the unit-space mass, and the unit support in the z-space has Haar mass 2/3. At j=2 the corresponding first digit of w0 is nonzero since its average on the units is positive and its average on 0 mod 3 is zero. Therefore ||w_2||_2>0, and
```
||w_j||_2 >= (sqrt(3)/5)^(j-2) ||w_2||_2 .
```
A Hölder exponent beta>log_3(5/sqrt(3)), in particular Lipschitz regularity, would give ||w_j||_2=O(3^(-beta*(j-1))), a contradiction. This rules out a type of one-sided certificate at 4/3, not the 4/3 growth conjecture. The obstruction is the missing nonunit register in the affine chart, and uses the same scaled weight on both shores.

## Replay (exact final inequalities)

Float iteration only proposes integer weights. Every final comparison is exact BigInt with downward rounding for the lower bound and upward rounding for the upper bound. Both cases check all 118098 unit lifts over 39366 states. The exact minimum scaled margins in this replay were 2713990997723442653288 and 4378656092350633140441, respectively.

```js
function certificate(k,p,q,upper,steps=38,cut=54) {
const mod=3**k,M=3*mod,U=[],I=new Int32Array(mod);
for(let i=1;i<mod;i++)if(i%3){I[i]=U.length;U.push(i);}
const offs=new Int32Array(3*U.length+1);let J=[],E=[];
for(let i=0;i<U.length;i++)for(let e=0;e<3;e++){
let z=U[i]+e*mod;offs[3*i+e]=J.length;
for(let a=1;a<=cut;a++){z=2*z%M;if(z%3===1&&((z-1)/3)%3){J.push(I[(z-1)/3]);E.push(a);}}
}
offs[offs.length-1]=J.length;J=Int32Array.from(J);E=Uint8Array.from(E);
let w=new Float64Array(U.length).fill(1),v=new Float64Array(U.length);
const f=Array.from({length:cut+1},(_,a)=>(q/p)**a);
for(let t=0;t<steps;t++){
let sum=0;
for(let i=0;i<U.length;i++){
let b=upper?0:Infinity;
for(let r=3*i;r<3*i+3;r++){
let s=0;for(let j=offs[r];j<offs[r+1];j++)s+=f[E[j]]*w[J[j]];
b=upper?Math.max(b,s):Math.min(b,s);
}
v[i]=b;sum+=b;
}
for(let i=0;i<U.length;i++)w[i]=v[i]*U.length/sum;
}
const W=Array.from(w,x=>BigInt(Math.round(1e9*x)));
let min=W[0], max=W[0];for(const x of W){if(x<min)min=x;if(x>max)max=x;}
const P=BigInt(p),Q=BigInt(q),D=10n**18n;
function quot(N,B){return upper?(N+B-1n)/B:N/B}
const c=Array.from({length:cut+1},(_,i)=>quot(D*Q**BigInt(i),P**BigInt(i)));
// Safe all-exponents tail: ignore eligibility completely and sum a geometric series.
const tail=upper?quot(D*Q**BigInt(cut+1),P**BigInt(cut)*(P-Q))*max:0n;
let margin=null;
for(let r=0;r<offs.length-1;r++){
let s=tail;
for(let j=offs[r];j<offs[r+1];j++)s+=c[E[j]]*W[J[j]];
const d=upper?D*W[Math.floor(r/3)]-s:s-D*W[Math.floor(r/3)];
if(margin===null||d<margin)margin=d;
}
return {k,p,q,upper,cut,steps,types:U.length,minimum:String(min),maximum:String(max),margin:String(margin),passes:min>0n&&margin>=0n};
}
for(const z of [[10,133273,100000,false],[10,33352,25000,true]]) {
  const r=certificate(...z);
  if(!r.passes) throw Error(JSON.stringify(r));
  console.log(r);
}
```
