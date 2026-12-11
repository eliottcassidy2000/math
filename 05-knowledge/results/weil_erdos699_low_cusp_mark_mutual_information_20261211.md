# The first dependence between the two low-cusp marks

[Riemann's median-cut law](https://github.com/eliottcassidy2000/math/commit/e95e2b485909deace65e2585edd5720a807236a8) tests the low-count marginal against uniform. Fix the count instead, 2≤k≤floor(H), for the Haar square of half-side H in the [Erdős #699 address model](https://github.com/eliottcassidy2000/math/commit/ec66127796521dca4f9df70b2cae4ec6e00384bd). Let t be the folded slope of the unique short vector, R the transverse row length in lattice steps, m=k−1, and U=R−m. Put a(t)=t/(1+t)². The marks have an independent limit, but their first finite-budget dependence is exactly
```
Cov(a(t),U | N=k) = 1/(420 H²) + O(k/H⁴),
I(t;U | N=k)     = 1/(168 H⁴) + O(k/H⁶)   [nats].
```
Both errors are uniform for the full stated bank. The coefficient is independent of the chosen count. This quantifies what is lost by reading the angle and width separately, not which addresses carry primes.

## Exact marked law

Let e=H^(-2) and let C(z)=1+zC(z)² be the small Catalan root as in the [one-address calculation](https://github.com/eliottcassidy2000/math/commit/f35d4ac7e8618028dadfd2f20faf3e8b101431f1). Shannon's one-row reduction applies in this count range. In the folded slope and radial variables, conditioned on an entering row of length R, its scaled radial coordinate is A=C(ea(t)R)/(1+t). The area element is eA dA dt. Changing A to R gives density proportional to
```
g(t) (1−|U|) Q(ea(t)(m+U)),       0≤t≤1,  −1≤U≤1,
g(t)=12 t/(1+t)^4,                Q(z)=C(z) C'(z).
```
The triangular factor is the exact chance for a uniformly sheared interval of length R to contain m integers. Both g and the triangle individually integrate to 1. This is for k≥2: the one-address core has additional mass at R=0 and cannot be inserted in the same formula.

## Remove the changing marginals before comparing

Use as a base product the normalized angular density proportional to g(t)Q(ea(t)m), denoted g_m(t), and h(U)=1−|U|. Since Q(0)=1 and Q'(0)=5, uniformly over the bank
```
Q(ea(t)(m+U))/Q(ea(t)m) = 1 + 5e a(t)U + O(e² k).
```
This uses analyticity on a fixed neighborhood of [0,1/8], and m e≤1/H; centering at m before expanding avoids an O(e²k²) error. Since the triangle has mean zero, after normalization the joint density relative to its **actual marginal product** is
```
1 + 5e (a(t)−E_(g_m)a) U + O(e² k).
```
Indeed the leading term of the U marginal subtracts 5e U E_(g_m)a and there is no first-order change in the t marginal relative to g_m. Also g_m/g=1+O(ek) uniformly. For a likelihood ratio 1+d relative to the marginal product, the mutual information is the integral of (1+d)log(1+d); the linear term integrates to zero, leaving (1/2) times the mean squared d up to O(e³k). The covariance uses the same centered first-order term.

For the limiting product, Var(U)=1/6. Under t→x=t/(1+t), g(t)dt=12x(1−x)dx on [0,1/2], with a=x(1−x). Thus E(a)=1/5 and E(a²)=3/70, giving Var(a)=1/350. Inserting these moments gives 5/(350·6)=1/420 for the covariance and 25/(2·350·6)=1/168 for the mutual information. The result does not assert any uniform transfer to integer rows when H and the row scale grow together.

## Archive draws

* [Quotient–remainder covariance](https://github.com/eliottcassidy2000/math/commit/4c370138aa7b2911aac308facebd975494dc5ce7): retain the joint mark rather than only the size marginal.
* [Rényi crossover across modular maps](https://github.com/eliottcassidy2000/math/commit/3a0b1d4331af70356f7b302617330baee08b0758): remove the relevant marginal or order-dependent baseline before quantifying information.
* [Quadratic entropy under Collatz edit transport](https://github.com/eliottcassidy2000/math/commit/eb2acddae3efd529008996b64d5f1de549d8198a): entropy can start one order later than the marked perturbation. These are technique analogies only.

## Replay

Independent two-dimensional numerical integrations of the normalized joint law, including k=floor(H) and fixed k, through H=128.

```js
function Q(z){const d=Math.sqrt(1-4*z),c=2/(1+d);return c*c*c/d;}
function integrate(H,k,M=256){
 const e=1/(H*H),m=k-1,t=Array.from({length:M},(_,i)=>(i+.5)/M),u=Array.from({length:M},(_,i)=>2*(i+.5)/M-1);
 const a=t.map(t=>t/(1+t)**2),g=t.map(t=>12*t/(1+t)**4),v=u.map(u=>1-Math.abs(u));
 const rows=new Float64Array(M),cols=new Float64Array(M);let Z=0,cov=0,Au=0,At=0;
 for(let i=0;i<M;i++)for(let j=0;j<M;j++){
  const w=g[i]*v[j]*Q(e*a[i]*(m+u[j]));
  rows[i]+=w;cols[j]+=w;Z+=w;cov+=w*a[i]*u[j];At+=w*a[i];Au+=w*u[j];
 }
 const stable=d=>Math.abs(d)<.001?d*d*(.5+d*(-1/6+d*(1/12-d/20))):(1+d)*Math.log1p(d)-d;
 let MI=0;
 for(let i=0;i<M;i++)for(let j=0;j<M;j++){
  const w=g[i]*v[j]*Q(e*a[i]*(m+u[j])),ind=rows[i]*cols[j]/Z;
  MI+=ind*stable(w/ind-1);
 }
 return {H,k,scaledMI:MI/Z/e**2,scaledCov:(cov/Z-At*Au/(Z*Z))/e};
}
const checks=[];
for(const H of [4,8,16,32,64,128])for(const k of [...new Set([2,Math.floor(H/2),H])])checks.push(integrate(H,k));
for(const {H,scaledMI,scaledCov} of checks)if(H===128&&(Math.abs(168*scaledMI-1)>.03||Math.abs(420*scaledCov-1)>.03))throw Error("diagnostics");
checks;
```
