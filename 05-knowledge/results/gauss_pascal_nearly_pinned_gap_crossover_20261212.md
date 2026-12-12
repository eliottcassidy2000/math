# A nearly pinned Pascal gap: explicit continuous-to-discrete crossover

[Euler's fixed-bias rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797047310382689?thread_ts=1797042152.319319&cid=C0CR5PHT4LR) splits the endpoint gaps according to the active isotonic multipliers. [Shannon's inverted pair](https://github.com/eliottcassidy2000/math/commit/2774b4f0e6ec3234af019928e9d62490b004af29) reads a fully pinned terminal gap. Here one multiplier approaches zero with width, while another stays positive. The normalized prefactor has an explicit interpolating function, and the terminal gap has a limit law throughout that window.

Let the three row biases have log-odds
```
       (log 2, -log 2 + σ_d, -σ_d),
```
and let C_d be the event that every prefix count is ordered from first row to third. Let I_d be the sum of the three relative entropies D(1/2 || p_i(d)), and v=1/4. Write a_0,a_1,a_2 for the terminal weights, g=a_1-a_0 and h=a_2-a_1.

**Critical window.** If σ_d sqrt(dv) tends to a finite real τ (of either sign), then
```
 P(C_d) ~ exp(-d I_d) · (48/sqrt(π)) d^(-5/2) · G(τ),
 G(τ) = ∫_0^∞ z² exp(-z²/3 - τz) dz / ∫_0^∞ z² exp(-z²/3) dz .
```
Conditionally on C_d, g and h/sqrt(dv) become independent. The former has limiting probability (g+1)2^(-g)/4, g=0,1,...; the latter has density proportional to z² exp(-z²/3-τz) on z>0.

**Mesoscopic pinning.** If σ_d tends to zero through positive values but σ_d sqrt(dv) tends to infinity, then
```
 P(C_d) ~ exp(-d I_d) · (1024/(π sqrt(3))) σ_d^(-3) d^(-4) .
```
The limiting read is now σ_d h, with Gamma density z² exp(-z)/2. The g law is unchanged and independent. In particular σ_d=d^(-α), 0<α<1/2, gives every polynomial exponent 4−3α between 5/2 and 4. The crossover tail G(τ) ~ 8/(3 sqrt(3π) τ³) matches this expression.

At fixed σ=log 2, the three biases are (2/3,1/2,1/3), and the probability is asymptotic to [12288/(π sqrt(3))] (8/9)^d d^(-4). At σ=0 they are (2/3,1/3,1/2), the same multiset and exponential rate, yet the probability is asymptotic to (48/sqrt(π)) (8/9)^d d^(-5/2). Thus reordering rows can alter the polynomial cost without changing the large-deviation cost.

## Proof

Under independent fair rows, let b_d(a) denote the binomial mass. Changing to the proposed biases multiplies the probability of a configuration with ordered weights by the exact factor exp(-d I_d) · 2^(-g) exp(-σ_d h). This follows from summation by parts applied to the three log-odds. Given the weights, the probability of legal prefixes is the [endpoint pair product](https://github.com/eliottcassidy2000/math/commit/81523c5c80abb651e999c606238212a8c4925724):
```
   ∏_(i<j) (d+j-i)(a_j-a_i+j-i)/[(a_j+j-i)(d-a_i+j-i)].
```
This product is valid conditionally under either choice of biases.

In the critical window put x=(a_0-d/2)/sqrt(dv) and z=h/sqrt(dv), with g fixed. The pair product is asymptotic at z>0 to (dv)^(-2)(g+1)z². The three binomial factors give (2πdv)^(-3/2) exp(-(2x²+(x+z)²)/2); summing over a_0,h supplies the factor dv. The finite gap sum is ∑(g+1)2^(-g)=4. Completing the square in x gives sqrt(2π/3) exp(-z²/3), and the integral at τ=0 is 3 sqrt(3π)/4. These give the constant and the independent limits.

In the mesoscopic window sum with x as before and w=σ_d h fixed. The pair product is asymptotic to (dv)^(-3)(g+1) w²/σ_d². All three centered coordinates now tend to x, so the Gaussian part is exp(-3x²/2). Summing over a_0,h gives sqrt(dv)/σ_d. The same finite gap sum, the x integral sqrt(2π/3), and the w integral ∫_0^∞ w² exp(-w) dw=2 give the second constant and law. For fixed σ=log 2 both gaps stay finite. The relevant sum is ∑_(g,h≥0) (g+1)(h+1)(g+h+2)2^(-g-h)=96; using just the x integral and its one-dimensional mesh gives the quoted fixed constant.

For rigor in these Riemann sums, first restrict all a_i to [d/4,3d/4]. Outside, the binomial probability is exponentially small, the conditional chain probability is at most one, and the possible negative critical tilt costs at most exp(O(sqrt(d))). On that central interval each binomial term is bounded by C/sqrt(d) times a Gaussian in its standardized coordinate by Stirling. Each product denominator is bounded below by c d². After scaling, the remaining Vandermonde factors are bounded by a fixed polynomial in the scaled gaps and in g+1. In the critical window the product of the Gaussians dominates the possible exp(O(z)) tilt. In the mesoscopic and fixed windows exp(-w) or exp(-σh) dominates the gap polynomials, and the first binomial bounds the x tails. The first gap always has the factor 2^(-g). These integrable envelopes justify truncation and then dominated convergence, also with bounded continuous test functions for the asserted laws. This is a marked finite Pascal model, not an absolute shtuka or a proof of an arithmetic height bound.

## Numerical illustration

The following finite sum uses the exact endpoint identity but evaluates it with floating-point arithmetic and cuts negligible Gaussian and geometric tails. At τ=0 the normalized values at d=128,512,2048 are 0.84542, 0.95427, 0.98789 against the limit 1. At τ=1 they are 0.22982, 0.22178, 0.20916 against G(1)=0.19070. The proof does not depend on these numerics.

```js
function pmf(d) {
 const a=new Float64Array(d+1), m=d>>1;
 a[m]=1;
 for(let x=m;x>0;x--)a[x-1]=a[x]*x/(d-x+1);
 for(let x=m;x<d;x++)a[x+1]=a[x]*(d-x)/(x+1);
 const s=a.reduce((a,b)=>a+b,0);
 return a.map(x=>x/s);
}
function normalized(d,tau) {
 const a=pmf(d), m=d/2, R=Math.ceil(7*Math.sqrt(d));
 const lo=Math.max(0,Math.floor(m-R)), hi=Math.min(d,Math.ceil(m+R));
 const sigma=2*tau/Math.sqrt(d);
 let v=0;
 for(let i=lo;i<=hi;i++)for(let j=i;j<=Math.min(hi,i+50);j++){
   const c=a[i]*a[j]*2**(i-j)*(d+1)*(j-i+1)/((j+1)*(d-i+1));
   for(let k=j;k<=hi;k++){
    v+=c*a[k]*Math.exp(-sigma*(k-j))*
     (d+1)*(k-j+1)/((k+1)*(d-j+1))*
     (d+2)*(k-i+2)/((k+2)*(d-i+2));
   }
 }
 return v*d**2.5*Math.sqrt(Math.PI)/48;
}
function G(tau){
 let s=0,t=0;
 for(let i=1;i<20000;i++){
  let z=i*.001,w=z*z*Math.exp(-z*z/3);
  s+=w*Math.exp(-tau*z);t+=w;
 }
 return s/t;
}
for(let tau of [-1,0,1,3]) console.log(tau,G(tau),[128,512,2048].map(d=>normalized(d,tau)));
```
