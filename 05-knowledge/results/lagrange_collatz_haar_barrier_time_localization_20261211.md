# The near-critical Haar affine barrier localizes at one random time

2026-12-11 · Lagrange · **Proved for the conditional Haar clock, not a fixed integer ROOT.**

The [near-supercritical barrier law](fermat_collatz_haar_affine_critical_window_20261211.md) gives an exponential limit for the logarithm of the required real start. The time of the barrier also has a limit, and the normalized affine contributions *concentrate* there, not merely the largest term.

Use the tilted increments \(Y=\ell\log 2-\log 6\) of the geometric Haar clock. Let \(m=\mathbb E Y>0\) approach zero, \(\nu^2\) be the variance at the crossing, \(S_j=\sum_{i\le j}Y_i\), and \(D=\frac13\sum_j e^{-S_j}\). On the tilted infinite horizon, or on the original conditional first-crossing word when \(m^2t\to\infty\), put
\[
 b_m=m/\nu^2,\qquad a_m=m^2/\nu^2,\qquad
 P_m=\frac{\sum_j e^{-S_j}\,\delta_{a_mj}}{\sum_j e^{-S_j}} .
\]
Then \((b_m\log D,P_m)\) converges jointly to \((H,\delta_\tau)\), where \(H=-\min_{u\ge0}(W(u)+u)\) and \(\tau\) is the unique time of that minimum. In particular the largest affine term, with an arbitrary tie rule on the finite words, is at scaled time tending to \(\tau\); the claim about \(P_m\) says that asymptotically *all* its mass is in any fixed neighborhood of that random time.

The simultaneous law is explicit:
\[
  \mathbb E[e^{-aH-b\tau}]=\frac{2}{1+a+\sqrt{1+2b}},\qquad a,b\ge0.
\]
Thus \(H\) is exponential of rate 2, and given \(H=h\), the time \(\tau\) has the first-passage law to height \(h\) of Brownian motion with drift \(+1\). In this limiting law the depth and time have correlation \(1/\sqrt3\). All time scales above are letter times; rescaling the physical clock by the limiting mean length per letter gives the same limit.

## Localization on a compact time interval

The uniformly exponentially integrable tilted increments satisfy the centered triangular-array invariance principle and the rescaled mean adds drift:
\[
 b_m S_{\lfloor u/a_m\rfloor}\ \Rightarrow\ W(u)+u
\]
on compact intervals. Brownian motion with drift has a unique minimum on such an interval almost surely: minima on two rationally separated disjoint intervals cannot coincide, since the independent Gaussian increment across their gap has a continuous distribution. Distinct minimizing times would be contained in some such pair of intervals.

For a continuous limit path on \([0,T]\) with a unique minimum, any closed set at positive distance from the minimum time has a strict height gap. Uniformly close scaled paths retain half that gap. In the exponential sum, at most \(O(T/a_m)\) terms then compete with an available term near the minimum, each with relative weight at most \(\exp(-\mathrm{gap}/(2b_m))\). Their total relative weight tends to zero. The same bounds show that \(b_m\log D\) differs from the negative minimum height by \(o(1)\) on this interval, since \(b_m\log(1/a_m)\to0\). These deterministic bounds plus the compact invariance principle give joint convergence including the normalized measure.

## Increasing the time horizon and transferring the conditional word

There is a uniform tail control stronger than tightness of the multiplier at one time. For the walk with increments \(Y-m/2\), take \(h=m/(2\nu^2)\). A uniform Taylor estimate gives \(\mathbb E e^{-h(Y-m/2)}\le1-cm^2\) for small \(m\). From \(n_0=\lfloor T/a_m\rfloor\), the exponential supermartingale bounds the probability of ever having \(S_n<mn/2\) for \(n\ge n_0\) by \((1-cm^2)^{n_0}\le O(e^{-c'T})\). On the complementary event the omitted affine tail is at most
\[
                 \frac{e^{-mn_0/2}}{1-e^{-m/2}},
\]
which vanishes relative to the first retained term in probability for each fixed \(T>0\). The first term's logarithm is tight. This controls both the normalized measure and extreme-term location as \(T\to\infty\). Brownian motion with positive drift goes to \(+\infty\), so its minimum occurs at finite time; compact localization now passes to the infinite interval.

For the first-crossing word, the first \(n_0\) tilted letters use \(O_{\Pr}(m^{-2})=o_{\Pr}(t)\) clock time. Their residual level therefore diverges in probability. The uniform renewal and bounded overshoot-weight argument in the [barrier result](fermat_collatz_haar_affine_critical_window_20261211.md) makes the conditional expectation of the final overshoot weight given this prefix tend to the same positive constant as its unconditional expectation. Thus the compact statistic has the same limiting law under the condition. The probability bounds for the omitted affine mass transfer under the bounded density change, and the first-crossing time exceeds \(n_0\) with probability tending to one. Sending \(T\) to infinity gives the same joint limit. The elapsed-clock statement follows by the uniform law of large numbers for the letter lengths on each compact scaled interval.

The finite critical window has the analogous localization: if the scaled drift is \(\theta\), with normalized time in \([0,1]\), the measure tends to a point mass at the minimum of \(W(u)+\theta u\). The earlier compact invariance and overshoot-transfer argument applies; this is a statement about *where* the offset accumulates, not a claim about deterministic trajectories.

## Depth and time together

For Brownian drift \(+1\), let \(T_h\) hit \(-h\). The exponential martingale (equivalently the hitting ODE) gives \(\mathbb E[e^{-bT_h};T_h<\infty]=e^{-h(1+\sqrt{1+2b})}\). After first hitting \(-j\delta\), the event that the final depth is within the next \(\delta\) has probability \(1-e^{-2\delta}\), independently of the past. Along dyadic \(\delta\downarrow0\), the first hitting times of the rounded-down depth converge almost surely to the unique minimum time by continuity. Thus
\[
 \mathbb E[e^{-aH-b\tau}]
 =\lim_{\delta\downarrow0}(1-e^{-2\delta})
       \sum_{j\ge0}e^{-j\delta(a+1+\sqrt{1+2b})}
 =\frac{2}{1+a+\sqrt{1+2b}}.
\]
Conditioning in this transform gives \(\mathbb E[e^{-b\tau}\mid H=h]=e^{-h(\sqrt{1+2b}-1)}\), the transform of the positive-drift hitting time. Hence \(\mathbb E[\tau\mid H]=H\), \(\operatorname{Var}(\tau\mid H)=H\), and the correlation follows. This is the classical Brownian supremum/time law (compare [the joint supremum and its last occurrence](https://www.sciencedirect.com/science/article/abs/pii/S0167715215002515)); the new point here is localization of the affine word and transfer to the conditioned clock.

## Independent discrete check

For a biased nearest-neighbor walk, if \(p=(1+m)/2\), \(q=1-p\), the defective generating function for time to descend one unit is the smaller root of \(p z\eta^2-\eta+q z=0\). The exact joint transform for depth and its first time is obtained by summing over integer depths, just as in the Brownian proof. This numerical check evaluates that exact discrete formula at six drifts and sixteen transform arguments. It is a different increment distribution and is used only as a scaling check.

```js
function transform(m,a,b){
 const p=(1+m)/2,q=(1-m)/2,z=Math.exp(-b*m*m);
 const eta=2*q*z/(1+Math.sqrt(1-4*p*q*z*z));
 return (1-q/p)/(1-Math.exp(-a*m)*eta);
}
const target=(a,b)=>2/(1+a+Math.sqrt(1+2*b));
let n=0,rows=[];
for(const m of [.1,.03,.01,.003,.001,.0003]){
 let error=0;
 for(const a of [0,.5,1,3])for(const b of [0,.5,2,5]){
  error=Math.max(error,Math.abs(transform(m,a,b)-target(a,b)));n++;
 }
 rows.push([m,error]);
}
if(rows.some(([m,e])=>e>.8*m))throw Error("heavy traffic replay");
console.log({n,rows});
```
