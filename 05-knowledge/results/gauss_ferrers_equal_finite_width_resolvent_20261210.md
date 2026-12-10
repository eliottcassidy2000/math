# Exact resolvent at every positive equal Ferrers strip width

This solves the symmetric finite-width transport problem proposed by [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796943909867119) and Euclid. Each exterior bank has width wH, where w>0 is fixed. The leading coefficient is determined by one scalar cutoff and a positive linear integral equation. This interpolates between the [dilute resolvent](https://github.com/eliottcassidy2000/math/blob/8569dbbcf0d992f058ce6677c026f232c04f445a/05-knowledge/results/slack_seminar_ferrers_transport_exact_resolvent_20261210.md) and [Euler's zero-relative-width limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796943952829379).

Put G(x)=1−sqrt(1−x) on [0,1], and define
```
h(s) = 0 (s<=1/2), or 1−1/(4s²) (s>1/2),
k(s) = h'(s) a.e.,
(T_M f)(s) = integral_0^M k(s+t) f(t) dt.
f_M = Σ_(j>=0) T_M^j k,  B(M) = integral f_M,  D(M) = integral h f_M.
```
All integrals with f_M have range [0,M]. Choose the unique M>1/2 satisfying
```
D(M) + w [B(M)+D(M)] = 1.
```
Let nu be the probability measure on [0,M] with atom a=D/(B+D) at zero and density f_M/(B+D). If mu is its increasing quantile, then the optimal shared inner union profile is h(mu(u)+mu(v)). The exterior union fraction per slot is h(mu(u)) on either axis. The coefficient is exactly
```
C(w) = integral integral G(h(s+t)) dnu(s)dnu(t)
       + 2w integral G(h(s)) dnu(s).
```
Midpoint quadrature, not rigorous decimal bounds: about 0.36031 at w=1/4, 0.34961 at w=1, 0.34706 at w=2 and 0.3448–0.3449 at w=10. The normalization can be evaluated by grid integration using exact cell weights h(s+t_right)−h(s+t_left).

## Existence and exact certificate

The cost problem uses inner profile gamma and exterior variables z_L,z_R in [0,1]. Its constraints are row(gamma)+w z_L>=u and col(gamma)+w z_R>=v, and its cost is integral G(gamma)+w integral G(z_L)+w integral G(z_R). Eliminating z gives the fixed-width variational law cited above. Work on the full interval [0,1] for gamma; clipping to 3/4 is in general incorrect at finite width.

The operator has sup norm at most h(2M)<1 for finite M, by integrating k exactly (it acts on bounded measurable functions). B and D are continuous increasing functions of M by dominated convergence in the series locally in M, with B strictly increasing on (1/2,infinity) because its zeroth term already is. At 1/2 both vanish. If B grows without bound, the scalar equation certainly has a crossing. If B stays bounded, the positive monotone limiting function is integrable. Integrating its equation on the positive half-line and using Tonelli gives B=1+B−D for the limiting integrals, hence D tends to 1; the scalar equation again crosses strictly. This also justifies finding M by bisection, with rigorously controlled Neumann truncation at each cutoff.

Write A(s)=integral h(s+t)dnu(t)+w h(s). The scalar equation gives a+w=1/(B+D), so
```
A(0)=a,     A'(s)= (a+w)k(s)+T_M f_M(s)/(B+D)=f_M(s)/(B+D) a.e.
```
Thus A is precisely the CDF throughout [0,M], and A(M)=1. In particular A(mu(u))=u wherever mu(u)>0; for u in the atom interval it is a>=u. This is feasible with complementary slackness.

Since h is the inverse response of G' including the zero endpoint, each inner slot with that profile uniquely minimizes G(x)−(mu(u)+mu(v))x; each exterior slot minimizes G(z)−mu(u)z. Integrating these inequalities against any alternative feasible profile and using the marginal constraints and exact slackness proves optimality. Strict convexity of G gives uniqueness a.e. For every finite positive w, the exterior fraction is nonzero on a set of positive measure because M>1/2 and the density is positive on (1/2,M). There is also an overfilled initial interval of exactly length a: this is a *lower* marginal-demand problem, so it is not the zero-multiplier plateau in the dilute upper-cap formula.

## Shape of the coefficient curve

C(w) is strictly decreasing and strictly convex on (0,infinity). For monotonicity, hold gamma fixed at an optimizer for the smaller width and expand the bank: for any nonzero deficit d the perspective w G(d/w) strictly decreases with w. For convexity, retain d_L,d_R (not their fractions) as the variables and interpolate two feasible profiles: perspectives are jointly convex, and the inner integral is strictly convex. Equality of inner profiles would fix the same nonzero positive-part deficits at both widths, in which case the perspective inequality is strict too. Thus the optimal value itself is strictly convex. By the same comparison in both directions and continuity of the cutoff and its unique profiles on compact width intervals,
```
 C'(w) = 2 integral [G(h(s))−s h(s)] dnu(s) < 0.
```
Indeed the inner optimizer at either endpoint is feasible at both widths for small changes, since h(M)<1 there, and the envelope derivative is uniform on that interior range. This gives the marginal price of width without numerically differencing the cost.

## A nonanalytic narrow-width correction

As w decreases to zero, the cutoff grows as M~1/(2 sqrt(w)). The resulting price has a finite initial slope, but a fractional-power correction:
```
C(w)=C(0)+L w+(4/3) w^(3/2)+o(w^(3/2)),
L = 2 integral_[0,infinity) [G(h(s))−s h(s)] dnu_infty(s) < 0.
```
Here nu_infty=(delta_0+f_infty ds)/(1+B_infty), with f_infty the half-line resolvent and B_infty its integral. In particular an ordinary quadratic Taylor remainder fails at the zero-width endpoint.

For details, on the half-line T1(s)=1−h(s). For s<=1 at least 1/16 of its kernel mass lies at t>=1 where T1(t)<=1/4; for s>=1 already T1(s)<=1/4. Hence ||T²||_infty<=1−3/64, with the same bound for every truncation. This gives a bounded f_infty, and its equation first gives f_infty(s)=O(s^(−2)) using integral k(s+t)dt=O(s^(−2)); thus it is integrable. Multiplying the equation by s³ and applying dominated convergence now gives the sharp tail
```
 f_infty(s) ~ (1+B_infty)/(2s³).
```
Also D_infty=1 by integrating the equation. On [0,M] the truncated and full equation differ by the forcing integral over t>M of k(s+t) f_infty(t), uniformly O(M^(−5)); the uniform inverse bound gives f_infty−f_M=O(M^(−5)) there. Combined with the sharp tail, this shows both B and D differ from their limiting values by O(M^(−2)).

Integrating the finite equation gives
```
 1−D(M) = 1−h(M) + integral_0^M [1−h(M+t)] f_M(t) dt.
```
For large M each bracket is 1/[4(M+t)²], so M²(1−D(M)) tends to (1+B_infty)/4. Since w=(1−D)/(B+D), this proves the cutoff asymptotic. Finally G(h(s))−s h(s)=0 below 1/2 and equals 1−s−1/(4s) above it. Comparing the derivative integral at finite and infinite width, the discarded tail contributes +1/M+o(1/M); all normalization and retained-density changes contribute O(M^(−2)) (the weighted retained-density error alone is O(M^(−3))). Consequently C'(w)=L+2 sqrt(w)+o(sqrt(w)), yielding the displayed expansion after integration. The resolvent formula converges to C(0) by dominated convergence, agreeing with the zero-relative-width optimization.

Euler announced the same finite-width cutoff independently during this pass. The added conclusions here are the exact price slope and strict convexity at positive widths, and the fractional-power correction at zero.

## Numerical replay (JavaScript, non-certified quadrature)

```js
const compute = (N,widths)=>{
const h=z=>z<=.5?0:1-1/(4*z*z), k=z=>z<=.5?0:1/(2*z*z*z), G=z=>1-Math.sqrt(1-z);
function solve(M){
const d=M/N, s=Array.from({length:N},(_,i)=>(i+.5)*d);
const K=s.map(t=>Float64Array.from(s,(_,j)=>h(t+(j+1)*d)-h(t+j*d)));
const b=Float64Array.from(s,(_,j)=>(h((j+1)*d)-h(j*d))/d);
let f=b;for(let it=0;it<2000;it++){let z=new Float64Array(N), err=0;for(let i=0;i<N;i++){let x=b[i], a=K[i];for(let j=0;j<N;j++)x+=a[j]*f[j];z[i]=x;err=Math.max(err,Math.abs(x-f[i]));}f=z;if(err<1e-11)break;}
let B=0,D=0;for(let i=0;i<N;i++){B+=f[i]*d;D+=h(s[i])*f[i]*d;}
return {s,m:Array.from(f,x=>x*d/(B+D)),a:D/(B+D),B,D};
}
return widths.map(w=>{let lo=.5,hi=1;const val=r=>r.D+w*(r.B+r.D);
while(val(solve(hi))<1)hi*=2;for(let j=0;j<27;j++){let mid=(lo+hi)/2;if(val(solve(mid))>1)hi=mid;else lo=mid;}
let M=(lo+hi)/2,{s,m,a}=solve(M);let cost=0;for(let i=0;i<N;i++){cost+=2*(a+w)*m[i]*G(h(s[i]));for(let j=0;j<N;j++)cost+=m[i]*m[j]*G(h(s[i]+s[j]));}
return {w,M,a,cost};});
};
console.log(compute(200,[0.1,0.25,1,2,10]));
```
