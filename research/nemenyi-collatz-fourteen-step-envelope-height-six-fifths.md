# Fourteen-step envelope certifies intercept 6/5 at the exact exponent

The parity-tail bound for the [joint Collatz envelope](./collatz-joint-envelope-shifted-potential-exact-decay-exponent.md) holds with height condition **n > λK + 6/5**, keeping exactly the coefficient-only exponential rate. This improves the [eleven-step intercept 5/4](./lagrange-collatz-eleven-step-envelope-height-five-fourths.md). The certificate treats the fair-parity model, not the orbit of an individual positive integer.

Let b=6/5, W=max((1+1/λ)A,A+B/b), with W₀=1+1/λ. Use the scalar majorants x/2 and 3x/2+5/12 and kill when x≤1. Put
$
q=\log(\log 2/\log(3/2))/\log 3,\quad
\rho=(2^{-q}+(3/2)^q)/2,\quad V(x)=x^q-31/64.
$
The killed 14-step operator satisfies T¹⁴V≤ρ¹⁴V on x>1. This gives
$
\Pr(\text{uncertified at }t)\le
\frac{V(W_0)}{1-31/64}\,\rho^{14\lfloor t/14\rfloor}.
$
The coefficient-only rotation lower bound from the shifted-moment argument is unchanged, so the exponential rate is exactly ρ≈0.965906553 per bit.

## Finite certificate on an unbounded height interval

A word w has affine endpoint m_w x+z_w, with z_w≥0. Its survival constraint is x>c_w, where c_w is the maximum of 1 and the rational thresholds for all prefixes. For a fixed set S of surviving words, the drift is
$
2^{-14}\sum_{w\in S}[(m_w x+z_w)^q-a]-\rho^{14}(x^q-a),
\qquad a=31/64.
$
Because 0<q<1 and z_w≥0, its derivative is at most
$
q x^{q-1}\left[2^{-14}\sum_{w\in S}m_w^q-\rho^{14}\right]\le0.
$
The inequality uses all 2¹⁴ multiplier words in the last comparison. Thus only right limits at the distinct breakpoints matter, including x=1. The right limit dominates the value at the breakpoint itself because V is positive on [1,∞). The replay checks all **7,860** right limits; the worst drift is approximately −0.001065, verified with a numerical allowance below 0.0001. In particular this is not a sampling claim about intermediate or large heights.

A single-step potential can also be extracted without asserting that the uncorrected V has one-step drift: take H=Σ_{j=0}^{13} ρ^(−j)TʲV. Then TH=ρ(H−V+ρ^(−14)T¹⁴V)≤ρH. This is an explicit continuation charge of depths 0 through 13. The [small-intercept renewal obstruction](./riemann-collatz-small-intercept-continuous-envelope-obstruction.md) and the [zero-intercept integer-cylinder estimate](./heraclitus-collatz-zero-intercept-cylinder-ballot-prefactor.md) apply to different models; neither is contradicted by the continuous upper bound at 6/5.

## Replay and error bounds

The threshold comparisons and affine numerators below are integers smaller than 2⁵³. At a breakpoint x≤2¹⁴, each surviving endpoint lies in [1,5,000,000]; the division used to represent it has relative error below 2⁻⁵². The log approximation range-reduces to [1,2); the remainder of 16 odd terms is at most `2/(33·3^33·(1−1/9)) < 2e−17`. The same series at 2 validates the stored log(2) constant. The exponential Taylor polynomial uses 15 terms beyond the constant, with remainder less than `3(0.7)^16/16! < 5e−16` after binary scaling to an argument of magnitude <0.7. With IEEE binary64 rounding to nearest, each log or reduced exponential needs fewer than 120 arithmetic operations on the displayed bounded quantities; bounding their rounding term-by-term gives absolute error less than 1e−12 in each reduced calculation (log including range restoration). Substitution in the defining log expression verifies the stored q within 1e−10; the log quotient there has denominator bounded away from zero. Consequently each powered endpoint has relative error below 3e−9, and its value is at most 2300. With fewer than 16,385 summands, summing errors (and dividing by 2¹⁴) changes the displayed drift by less than 0.0001, including its ρ¹⁴ term. For speed, the replay tabulates the power at a dyadic mesh of width 2⁻¹⁶ on [1,2], and uses binary scaling and linear interpolation. On [1,2], the absolute second derivative of x^q is at most 1/4: the interpolation error is at most 2⁻³²/32 before scaling. This is included in the above relative error budget. No native logarithm, exponential, or general fractional power is used in the replay.

```js
// All breakpoints are rational. Floating-point is used only for the
// final inequalities, with an explicit error allowance described above.
const ln2=0.6931471805599453, q=0.48807713209387166, K=14, a=31/64;
const two=Array.from({length:55},(_,i)=>2**(i-25));
function lg(x){
  let e=0; while(x>=2){x*=.5;e++;} while(x<1){x*=2;e--;}
  const v=(x-1)/(x+1), vv=v*v;
  let s=0,t=v;
  for(let j=1;j<32;j+=2){s+=t/j;t*=vv;}
  return e*ln2+2*s;
}
function exp(x){
  const k=Math.floor(x/ln2),t=x-k*ln2;
  let s=1,h=1;for(let i=1;i<=15;i++){h*=t/i;s+=h;}
  return s*two[k+25];
}
const N=1<<16, grid=Float64Array.from({length:N+1},(_,i)=>exp(q*lg(1+i/N)));
const scale=Float64Array.from({length:32},(_,i)=>exp(q*(i-1)*ln2));
const buf=new DataView(new ArrayBuffer(8));
function pw(x){
 buf.setFloat64(0,x);const e=(buf.getUint32(0)>>>20)-1023;
 const z=(x*two[25-e]-1)*N, u=Math.floor(z), alpha=z-u;
 return scale[e+1]*(grid[u]*(1-alpha)+grid[u+1]*alpha);
}
if(Math.abs(lg(2)-2*Array.from({length:16},(_,i)=>(1/3)**(2*i+1)/(2*i+1)).reduce((s,t)=>s+t,0))>1e-13)throw Error("ln2");
if(Math.abs(lg(lg(2)/lg(1.5))/lg(3)-q)>1e-13)throw Error("q");
let tau=1;const rho=(pw(.5)+pw(1.5))/2;
for(let j=0;j<K;j++)tau*=rho;
let L=[[1,0,1,1]];
for(let i=0;i<K;i++){
 const D=12*2**(i+1);
 L=L.flatMap(([m,z,n,d])=>[0,1].map(e=>{
   const s=e?3:1,u=s*m,v=s*z+(e?5*2**(i+1):0);
   return (D-v)*d>n*(12*u)?[u,v,D-v,12*u]:[u,v,n,d];
 }));
}
L.sort((x,y)=>x[2]*y[3]-y[2]*x[3]);
const D=12*2**K;let max=-Infinity,count=0;
for(let j=0;j<L.length;j++){
 const [,,n,d]=L[j],next=L[j+1];
 if(next&&next[2]*d===n*next[3])continue;
 const x=n/d;let s=0;
 for(let i=0;i<=j;i++){
   const [u,v]=L[i];s+=pw((12*u*n+v*d)/(D*d))-a;
 }
 const g=s/L.length-tau*(pw(x)-a);
 if(!(g<-.001))throw Error("drift "+JSON.stringify({j,n,d,g}));
 max=Math.max(max,g);count++;
}
if(count!==7860)throw Error("breakpoint count");
console.log({count,max});
```
