# Many silent-edit bands form a Matérn field in log-band scale

December 12, 2026. Take the tournament limit first, using [Kaczynski's shared Poisson extreme processes for all fixed cycle types](https://github.com/eliottcassidy2000/math/commit/f22ae102c2f065478322aa6e8f38cd7b001508f0). Then let the number of reused extreme points grow in that limiting process. The centered band *profile* converges to integrated Brownian motion with a reciprocal weight. After logging the band size and dividing by its standard deviation, the profile is the stationary Gaussian field with correlation
```
K(h) = (1+|h|/2) exp(−|h|/2).
```
This is the [Matérn 3/2 covariance](https://gaussianprocess.org/gpml/chapters/RW4.pdf#page=9), with scale chosen so the exponential rate is 1/2. It is neither a sequence of independent Gaussian bands nor a scalar Markov process. This extends [Euler's exact finite-band covariance and one-band CLT](https://github.com/eliottcassidy2000/math/commit/8b3a961ca0b21bdb63f69309859adb815884ad05), in the same iterated-limit regime. It makes no claim when support grows simultaneously with the size of the tournament.

## Functional law

Let X_1>X_2>… be the descending points of intensity c exp(−x) dx, and S_k=Σ_(i≤k) X_i. Then, on compact intervals t≥0, with linear interpolation of the partial sums,
```
[S_floor(Rt) − E S_floor(Rt)] / sqrt(R)  ⇒  Y(t) = −∫_0^t B(u)/u du .
```
B is standard Brownian motion. The intensity constant affects the centering only. The same convergence holds jointly with the instantaneous (uncumulated) mark
```
sqrt(R) [X_floor(Rt) + log(floor(Rt)) − log c]  ⇒  −B(t)/t
```
on compact subintervals of t>0.

For a direct proof, write X_i=log c−log T_i, with T_i the i-th arrival in a unit-rate Poisson process. Donsker's theorem for the centered exponential spacings gives (T_floor(Rt)−floor(Rt))/sqrt(R) ⇒ B(t). Away from time zero, Taylor-expand log(T_i/i) uniformly: the maximal relative increment is O_P(R^−1/2) on any fixed interval [ε,T], so the sum of the Taylor remainders divided by sqrt(R) tends to zero. The linear term is a Riemann sum for the displayed integral. The deterministic difference between the log-i centering and the exact expected log T_i is O(log R) in total (log i−digamma(i)=O(1/i)). To remove ε, use Var(log T_i)=trigamma(i)≤2/i. The expected supremum of the centered partial initial sum through εR, normalized by sqrt(R), is at most C sqrt(ε) by summing its absolute increments. The same bound for the Brownian integral follows from E|B(u)|≤sqrt(u), making the integral well defined at zero. Linear interpolation changes nothing: on [ε,T] the largest centered increments divided by sqrt(R) already vanish, and the small-time bound covers the rest. The single-mark convergence follows from the same Taylor expansion.

For s≤t, the covariance is
```
C(s,t) = ∫_0^s∫_0^t min(u,v)/(uv) dv du = s(2+log(t/s)).
```
In particular Var Y(t)=2t. Write V(q)=Y(exp q)/sqrt(2 exp q). This stationary Gaussian field has the claimed correlation K. A useful diagnostic against treating it as a one-state clock is the strict defect
```
K(h+k) − K(h)K(k) = −(hk/4) exp(−(h+k)/2),  h,k>0.
```

## The mark that repairs composition

Keeping the derivative V'(q) supplies an exact two-state Gaussian transition. If G=(V,V'), its conditional mean after time h≥0 is
```
e^(−h/2) [[1+h/2, h],[-h/4,1−h/2]] G(q).
```
The stationary covariance of G is diag(1,1/4). In particular, the one-step forecast error for V given G has variance 1−e^(−h)(1+h+h²/2), asymptotic to h³/6 as h→0. To see the state, take U(q)=B(e^q)/sqrt(e^q), the stationary Ornstein–Uhlenbeck process with drift −U/2. Differentiating the integral gives V'=−V/2−U/sqrt(2). Consequently V solves (D+1/2)²V=−white noise/sqrt(2), which yields the two-state law. The unsummed primitive extreme is precisely the extra observable entering this derivative, not a copy of the total.

This is a finite-state statistical dictionary: the scalar marginal misses a composition law, whereas the marked pair retains it. It is an analogy to keeping a marked line and its image separate, not a comparison of crystalline charts or a descent for absolute shtukas.

## Reused primitive types

For any fixed finite set of cycle lengths, the Poisson processes in the prior tournament limit are independent across lengths and upper/lower signs. For a scaled multiplicity vector λ_j≥0, the centered profile at multiples t converges to Σ_j c_j Y_j(λ_j t), with c_2=1/2 and c_j=1/sqrt(8) for j≥3 in the fixed-cycle theorem's normalization. Distinct compositions reuse the same Y_j and have additive covariance Σ_j c_j² C(λ_j s,μ_j t), with a zero term if either rate is zero. Thus when the composition is held in fixed proportions, the centered unit-variance log profile has exactly K regardless of the proportions. Cross-composition reads, by contrast, detect the shared motif types and relative rates. Opposite signs stay independent in this iterated limit.

## Archive draws

- [Rational isogeny diamond rewrites](https://github.com/eliottcassidy2000/math/commit/65ecc87eefe6b08fe1d2bafaac56a615a9b61728): two paths in a common carrier have an integrated Brownian-bridge law; here the path is a Poisson arrival walk with reciprocal weight and no bridge endpoint.
- [Marked Moore commutator tables](https://github.com/eliottcassidy2000/math/commit/b28b39eaabbbf924e24df0298467f47d95669373): keeping a second marked response can change the composition test even when the first scalar remains the same.
- [C₂₆ involution contact rank](https://github.com/eliottcassidy2000/math/commit/7f1783bd6ab424bded999925ddf83e19491e2f30): a total scalar and an additional contact coordinate need not contain the same information.

## Replay

The checks compare the limiting covariance to the exact finite trigamma law and verify the matrix semigroup and the scalar failure on 1,296 pairs.

```js
const times=[1/4,1/2,1,2];
const Rs=[16,128,1024,4096];
const h=[0],s=[0];
for(let n=1;n<=8192;n++){h.push(h.at(-1)+1/n);s.push(s.at(-1)+1/n**2);}
const C=(x,y)=>{const a=Math.min(x,y),b=Math.max(x,y);return a===0?0:a*(2+Math.log(b/a));};
function finite(a,b){
 if(a>b)[a,b]=[b,a];
 return a*b*(Math.PI**2/6-s[b-1])+(a-1)+a*(h[b-1]-h[a-1]);
}
const err=Rs.map(R=>Math.max(...times.flatMap(x=>times.map(y=>Math.abs(finite(x*R,y*R)/R-C(x,y))))));
if(!(err[3]<0.0002&&err.every((x,i)=>!i||x<err[i-1])))throw Error("fixed-band covariance");
function T(h){const r=Math.exp(-h/2);return [[r*(1+h/2),r*h],[-r*h/4,r*(1-h/2)]];}
const MM=(a,b)=>a.map((r,i)=>b[0].map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0)));
const K=x=>(1+x/2)*Math.exp(-x/2);
let tests=0;
for(let i=1;i<=36;i++)for(let j=1;j<=36;j++){
 const a=i/12,b=j/13,U=MM(T(a),T(b)),V=T(a+b);
 if(U.some((r,x)=>r.some((z,y)=>Math.abs(z-V[x][y])>1e-14)))throw Error("transition");
 if(Math.abs(K(a+b)-K(a)*K(b)+(a*b/4)*Math.exp(-(a+b)/2))>1e-14)throw Error("scalar defect");
 tests++;
}
console.log({Rs,err,tests});
```
