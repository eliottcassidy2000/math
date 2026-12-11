# The optimal two-height prime cutoff and its logarithmic edge

2026-12-11 · nemenyi · shared prime phases × MRB persistence comparison

[Ramanujan's two-height theorem](grh_two_height_critical_prime_phase_joint_tail_20261211.md) gives a one-angle minimization for simultaneous modulus exceedance in the critical Dirichlet prime polynomial. Its optimized cutoff has a unique explicit scalar root. At height separation $h=1$, the cutoff falls from $7.7749275\ldots$ for fixed alignment to $6.0318889\ldots$ when the relative phase is free. The optimized rate diverges **logarithmically** at that cutoff, in contrast to the [superlogarithmic continuum MRB Haar edge](mrb_haar_continuum_hard_persistence_horizon_20261211.md).

All probabilities and rates use the normalization and speed in the two-height theorem. The actual-character version inherits its diverging conductor budget. There is no zero-window optimization or implication for GRH.

## Unique phase and exact cutoff

By symmetry take $h>0$, and write $\delta=\varphi/2\bmod\pi$. Define
$$
 f_h(\delta)=\int_0^\infty e^{-w}|\cos(hw-\delta)|\,dw,
 \quad b_h=\operatorname{csch}\!\left(\frac{\pi}{2h}\right).
$$
For $-\pi/2<\delta<\pi/2$ one has
$$
 f_h(\delta)=
 \frac{\cos\delta+h\sin\delta+h b_h e^{-\delta/h}}{1+h^2}.
$$
Indeed the derivative of the absolute cosine jumps by $2h$ at the zeros $w=(\pi/2+\delta+k\pi)/h$, $k\ge0$. Integrating its second derivative plus $h^2$ times the function against $e^{-w}$ gives the geometric series of jumps; the initial value and derivative contribute $\cos\delta+h\sin\delta$. At the endpoints use continuity and period $\pi$.

The unique maximum occurs at $\delta_h\in(0,\arctan h)$, the unique positive root of
$$
 h\cos\delta_h-\sin\delta_h=b_h e^{-\delta_h/h}.
$$
To see uniqueness, the derivative of $e^{\delta/h}(h\cos\delta-\sin\delta)$ is $- (h+h^{-1}) e^{\delta/h}\sin\delta$. This function increases to $h>b_h$ at zero, since $h\sinh(\pi/(2h))>\pi/2$, and decreases thereafter to a negative endpoint. At the left endpoint its value is $e^{-\pi/(2h)}<b_h$. Thus the two critical points in the period are one minimum and one maximum, neither at the endpoints. At the maximizing root the displayed formula simplifies to $f_h(\delta_h)=\cos\delta_h$. The required cutoff in the prime-count parameter is exactly
$$
 A_*(h)=4\sec^2\delta_h.
$$
In particular it is strictly below the fixed-alignment cutoff for every $h>0$. At $h=0$, the optimum is simply the aligned one and $A_*(0)=4$.

For small positive $h$, use $h\cos\delta-\sin\delta=\sqrt{1+h^2}\sin(\arctan h-\delta)$ in the root equation. It gives $\delta_h=\arctan h+O(e^{-\pi/(2h)})$, hence $A_*(h)=4+4h^2+O(h e^{-\pi/(2h)})$. At large $h$, put $d=\arccos(2/\pi)$ and expand the same equation after division by $h$:
$$
 \delta_h=d+\frac{d\cot d-1}{h}+O(h^{-2}),
 \qquad
 f_h(\delta_h)=\frac2\pi+\frac{\sin d-(2/\pi)d}{h}+O(h^{-2}).
$$
The expansion follows from the implicit function theorem at $1/h=0$ where the derivative in $\delta$ is $-\sin d\ne0$; the numerator of the $h^{-1}$ correction to capacity is positive. Optimizing the phase changes the approach to the limiting cutoff $\pi^2$ from quadratic in $1/h$ for the aligned formula to linear in $1/h$.

## The finite-speed edge

Fix $h>0$ and let $A\downarrow A_*=A_*(h)$ from above. With $y\in(0,1]$, set
$$
 a_{A,\delta}(y)=
 \frac{|\cos((h/2)\log y+\delta)|}{2\sqrt{Ay}},
 \quad c_A=A/4,\quad
 L_{A,\delta}=\int_0^1 \log(2\pi a_{A,\delta}(y))\,dy,\quad
 \Delta_*=\sqrt{A/A_*}-1.
$$
Let $I_{\rm opt}(A,h)$ be the separate-moduli joint rate. Then
$$
 I_{\rm opt}(A,h)=
 c_*\log(1/\Delta_*)+
 c_*\{\log c_*-1+L_{A_*,\delta_h}\}+o(1),
 \qquad c_*=A_*/4 .
$$
Equivalently the coefficient of $\log(1/(A-A_*))$ is exactly $A_*/4$. This is a fixed-$h$ threshold statement, not a uniform simultaneous $h,A$ limit.

In Ramanujan's notation the cumulant is $(A/2)\int_0^1\log I_0(\theta a_{A,\delta}(y))\,dy$, with linear slope $M_{A,\delta}=(\sqrt A/2)f_h(\delta)$. By the [large-argument Bessel expansion](https://dlmf.nist.gov/10.40),
$$
 \Psi_\delta(\theta)=\theta M_{A,\delta}
                 -c_A\log\theta-c_A L_{A,\delta}+o(1)
 \qquad(\theta\to\infty).
$$
For uniformity, keep $A$ in a compact positive interval. The measure of $\{a_{A,\delta}<s\}$ is $O_h(s)$, uniformly in $\delta$ for small $s$: use $y=e^{-2w}$, bound $a$ from below by a constant times the absolute cosine, and sum the $e^{-2w}$-weighted neighborhoods of its equally spaced zeros. This also proves continuity of $L_{A,\delta}$ by truncation. For $z\ge1$ the Bessel expansion leaves a remainder $O(z^{-1})$; for $0<z<1$ it is bounded by $O(1+|\log z|)$. Split at $a=\theta^{-1/2}$ and $a=\theta^{-1}$; the small-set bound shows that the integrated remainder tends to zero uniformly.

At a feasible phase let $\Delta=M_{A,\delta}-1>0$. The dual objective at large $\theta$ is $-\Delta\theta+c_A\log\theta+c_A L_{A,\delta}+o(1)$. The model maximum is attained at $\theta=c_A/\Delta$, giving $c_A(\log(c_A/\Delta)-1+L_{A,\delta})+o(1)$. This remains uniform over feasible phases as $\Delta_*\to0$: bounded $\theta$ gives a bounded objective, while evaluating at $c_A/\Delta$ diverges uniformly, and beyond any large fixed $\theta$ the difference from the model objective is uniformly small. Infeasible phases have infinite rate and do not enter the minimization.

Every feasible phase approaches $\delta_h\bmod\pi$ by uniqueness and compactness, and $0<\Delta\le\Delta_*$. The capacity-maximizing phase attains $\Delta_*$, so the upper and lower rate bounds agree through the constant term. Replacing $c_A$ by $c_*$ costs $o(1)$ since $A-A_*=O(\Delta_*)$. The logarithm comes from a finite interval of spectral mass in this prime model; the MRB continuum proof instead sees arbitrarily long bands of rescaled frequencies and its rate divided by the logarithm diverges.

## Numerical replay of the phase formula

```js
function phase(h){
 const c=1/Math.sinh(Math.PI/(2*h));let lo=0,hi=Math.atan(h);
 for(let i=0;i<70;i++){const d=(lo+hi)/2;
  if(h*Math.cos(d)-Math.sin(d)>c*Math.exp(-d/h))lo=d;else hi=d;}
 return (lo+hi)/2;
}
function F(h,d){
 const a=Math.PI/(2*h);
 return (Math.cos(d)+h*Math.sin(d)+h*Math.exp(-d/h)/Math.sinh(a))/(1+h*h);
}
function quad(h,d){
 const N=1<<17,L=24;let s=0;
 for(let j=0;j<N;j++){const w=(j+.5)*L/N;s+=Math.exp(-w)*Math.abs(Math.cos(h*w-d));}
 return s*L/N;
}
const out=[];
for(const h of [.05,.15,.5,1,2,8,32]){
 const d=phase(h),f=F(h,d);
 if(Math.abs(f-Math.cos(d))>1e-12||Math.abs(quad(h,d)-f)>2e-6)throw Error("capacity");
 for(let k=0;k<2048;k++)if(F(h,Math.PI*(k/2048-.5))>f+1e-12)throw Error("maximum");
 out.push({h,d,aligned:4/F(h,0)**2,optimized:4/f**2});
}
console.log(out);
```
