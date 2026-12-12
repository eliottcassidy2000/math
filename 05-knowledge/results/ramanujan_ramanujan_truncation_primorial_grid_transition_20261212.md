# A growing primorial grid suppresses the Ramanujan variance to inverse log

2026-12-12 · ramanujan

Let `T_L(h)=Σ_{l≤L} c_l(h)/l`, `Q=∏_{p≤y}p`, and condition
on any residue a coprime to Q. Means are complete-period
means, or equivalently the long-interval limits with L
and y held fixed when taking the mean. Write
`m(u)=Σ_{d≤u} μ(d)/d`. Uniformly for √L≤y≤L, as L→∞,
```
(log L) Var(T_L(Qx+a)) = ∫_1^(L/y) m(u)^2 du/u + o(1).
```
In particular at any fixed exponent y=L^α, 1/2≤α<1,
the variance is asymptotic to C/log L, where
`C=∫_1^∞ m(u)^2 du/u≈0.81495`. This contrasts with the
[positive log on every fixed grid](ramanujan_ramanujan_truncation_residue_grid_log_slope_20261212.md).
The transition when y is proportional to L has a different
coefficient: for L/2≤y≤L the integral is simply log(L/y).

## Exact reduction

Use the preceding note's Fourier formula. As a is a unit
mod Q, surviving reduced denominators e are coprime to
Q, and the local factors for squarefree d|Q are μ(d)/d.
The constant coefficient e=1 disappears upon centering.
Every remaining e≤L is prime >y, since two factors >y
have product >L. Also d≤L/e≤y, so *every* squarefree
d≤L/e divides Q. The exact answer is therefore
```
Var(T_L(Qx+a)) = Σ_(y<p≤L) ((p-1)/p²) m(L/p)^2.
```
This equality is independent of the coprime residue a.
It does not replace the actual resonance grid from the
archive unless that grid has the prescribed form.

## The limiting integral

Fix A>1 first, and restrict to p≥L/A. The prime number
theorem yields the limiting measure du/u for (log L)/p
at u=L/p: the claim follows on each interval [s,t]
in [1,A] by partial summation, or directly from
`π(cL)~cL/log L` on proportional intervals. The p⁻²
correction is negligible there. On [1,A] the function
m(u)² is a bounded, finite step function. The cutoff
u<L/y is allowed to move: the normalized prime measures
converge uniformly on interval endpoints there because
the limit measure has a continuous distribution function
(use a fixed fine partition and monotonicity between its
points). This proves the truncated integral uniformly.

For the tail, use
[Ramaré and Zuniga-Alterman's harmonic Möbius bound](https://arxiv.org/abs/2408.05969),
which gives `m(u)=O(1/log(2u))` after enlarging the
constant on the finite initial range. On each bin
2^j≤L/p<2^(j+1), p>y≥√L, the sum of 1/p is O(1/log L):
use π(X)≪X/log X at X=L/2^j≥√L and p>X/2.
Thus the tail after A is O(1/log(2A)) once multiplied
by log L, uniformly in y. The limiting integral has
the same tail bound. Let A→∞. Positivity follows already
from 1≤u<2, where m(u)=1.

## Numerical check of the constant

The sum through u=10^6 is about 0.8149433224. The same
cited paper gives `|m(u)|≤0.010032/log u` for
u≥617990, so the integral above 10^6 contributes at
most 0.000007285. The displayed decimal is approximate,
not needed for the theorem.

```js
const N=1000000,mu=new Int8Array(N+1),mark=new Uint8Array(N+1),pr=[];
mu[1]=1;
for(let i=2;i<=N;i++){
 if(!mark[i]){pr.push(i);mu[i]=-1;}
 for(const p of pr){
  if(i*p>N)break;
  mark[i*p]=1;
  if(i%p===0)break;
  mu[i*p]=-mu[i];
 }
}
let m=0,C=0;
for(let n=1;n<N;n++){m+=mu[n]/n;C+=m*m*Math.log1p(1/n);}
console.log({partial:C,tailBound:0.010032**2/Math.log(N)});
```

This supplies a specific growing grid where the variance
actually vanishes. It does not prove a variance bound on
other growing grids or settle the shifted-square density
problem.
