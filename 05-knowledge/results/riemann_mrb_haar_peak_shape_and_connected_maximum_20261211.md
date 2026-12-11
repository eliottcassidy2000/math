# The whole connected MRB Haar peak is a Gamma-scaled Brownian excursion

2026-12-11 · riemann · **PROVED for the local Haar limit**. The [microscopic Brownian limit](mrb_haar_extreme_excursion_brownian_drift_20261211.md) and [connected-width law](mrb_haar_extreme_component_gamma_and_occupation_20261211.md) identify the two first crossings and the sampled location. The entire connected peak has a simple path law: conditional on its width, the shape rescaled to unit duration and divided by the square root of the width is a standard Brownian excursion. This normalized shape is independent of both the Gamma width and the uniform sampled location. In contrast, the *apex location* is not uniform.

The connected maximum excess, in the height units of the Brownian limit, has the explicit distribution
\[
 \Pr(M\le y)=\frac{\sinh y-y}{\cosh y-1},\quad y>0.
\]
Its mean is \(2\); the corresponding maximum over all recrossings of the local two-sided process instead has mean \(5/2\).

## Path law, not just endpoint lengths

In canonical time let \(Y(t)=E+B(t)-|t|/2\), with \(E\) exponential of mean one, independent of the two Brownian halves. Let \(V,W\) be the positive times to the first zero on the left and right. Let \(L=V+W,\ U=V/L\). The joint density in the prior note yields \(L\sim\Gamma(1/2,8)\) (scale 8) and \(U\sim\mathrm{Uniform}(0,1)\), independently.

Given \((E,V,W)=(x,v,w)\), the left reversed segment and right segment are conditionally independent first-passage bridges between 0 and \(x\). They have the same bridge law as for zero drift: at a fixed first-passage time \(t\) the Radon–Nikodym factor for drift \(-1/2\) is \(e^{x/2-t/8}\), a constant on the conditioned path. Moreover the conditional density of \(E\) given \(v,w\) is proportional to
\[
 x^2\exp\!\big[-x^2(1/v+1/w)/2\big],\quad x>0.
\]
To see that this is the correct middle-height law for a Brownian excursion of duration \(v+w\), let \(p_t\) denote the standard Gaussian transition kernel and \(q_t(a,b)=p_t(b-a)-p_t(b+a)\) the kernel killed at zero. Positive Brownian bridges from \(\varepsilon\) to \(\varepsilon\), in the \(\varepsilon\downarrow0\) limit, give the excursion. At time \(v\) their height density is proportional to \(q_v(\varepsilon,x)q_w(x,\varepsilon)\), with \(q_t(\varepsilon,x)/(2\varepsilon)\) converging to the driftless first-passage density \(x p_t(x)/t\). On each side, intermediate transition densities have the same killed kernel, so conditional on the middle height these paths are precisely the two first-passage bridges just identified. Thus \(Y(-V+Lz)/\sqrt L\), \(0\le z\le1\), is a standard unit excursion conditional on \(v,w\); in particular its law is independent of \((L,U)\).

The first-crossing continuity argument from the prior width result also gives the normalized path convergence for the original Haar peak. On any compact window containing both first drops, convergence of the drops and uniform convergence of the underlying paths imply uniform convergence of the reparametrized paths, and \(L>0\) almost surely. The probability of either drop lying outside the window tends to zero as the horizon grows. This does not give uniform integrability of the finite-threshold width or height.

The maximum's fractional location consequently has the unit excursion's apex law, not the law of \(U\). For a direct contrast, use the [three-dimensional Bessel bridge representation](https://statistics.berkeley.edu/tech-reports/545), so the excursion is the norm of a three-dimensional Brownian bridge. If its maximum is attained before time \(\epsilon\), then either the first \(\epsilon\) of the bridge reaches height \(\delta\), or the entire excursion stays below \(\delta\). The first event has probability \(O(e^{-c\delta^2/\epsilon})\) by the Gaussian maximal inequality (write the bridge as \(B_s-sB_1\)). The second implies that the bridge norms at any \(k\) fixed interior times are at most \(\delta\); the joint Gaussian density bounds its probability by \(O_k(\delta^{3k})\). Taking \(\delta=\epsilon^{1/4}\) gives a smaller endpoint probability than every fixed power of \(\epsilon\), whereas a uniform location has endpoint probability exactly \(\epsilon\). These estimates apply to the first time of the maximum even without invoking uniqueness.

## A closed form for the connected maximum

For one half started at \(x<y\), the probability of reaching \(y\) before zero solves \(h''-h'=0\), \(h(0)=0,\ h(y)=1\). It is \((e^x-1)/(e^y-1)\). Given the common height \(E=x\), the two sides are independent, so
\[
 \Pr(M\le y)=
 \int_0^y e^{-x}\left(\frac{e^y-e^x}{e^y-1}\right)^2\,dx
 =\frac{\sinh y-y}{\cosh y-1}.
\]
More concretely, \(1-F_M(y)=-2\,\frac{d}{dy}[y/(e^y-1)]\). It follows that \(\mathbb E M=2\) and for real \(a>1\),
\[
 \mathbb E[M^a]=2a(a-1)\Gamma(a)\zeta(a).
\]
Here the zeta identity follows by expanding \(1/(e^y-1)\) into positive exponentials and integrating; in particular the second moment is \(2\pi^2/3\). For comparison, if all returns are permitted, the maximum is \(E+\max(E_1,E_2)\) with \(E_1,E_2\) independent unit exponentials, also independent of \(E\). The maximum on a single negatively drifted half has the extra unit exponential by the same hitting-probability calculation with the lower boundary sent to \(-\infty\). This total local maximum has mean \(1+3/2=5/2\), and is not the global maximum of the unconditioned stationary Haar model.

## Dictionary entry: a marked section of an orbit

The objects are positive components of the local limiting path; cutting and reversing its left portion gives an ordered pair of bridge segments. The ordinary width is invariant under forgetting both the sample and the shape; the ordered bridge pair retains the sampled section and the shape. After scaling, the section is a uniform read, but the extremal location is an intrinsic statistic of the shape and sees a different distribution. This is analogous to keeping a marked time and the directed return order in Rule 30 rather than identifying all positions on a necklace. There is no equality to a tournament or cellular automaton law. The incompatible endpoint probabilities above give a concrete test of what gets lost.

## Numerical diagnostic

Run in Node to compare the height integral to its closed form and check two moments. This quadrature is not used in the proof.

~~~js
function cdf(x){
 if(x===0)return 0;
 if(x<0.025)return x/3-x**3/90+x**5/2520;
 const u=Math.exp(-x);return (1-u*u-2*x*u)/(-Math.expm1(-x))**2;
}
function tail(x){if(!x)return 1;const u=Math.exp(-x);return 2*u*(x-1+u)/(-Math.expm1(-x))**2;}
let checks=0;
for(const y of [.01,.025,.1,.25,.6,1,2,5,10,20]){
 const N=200000,num=y/N,k=-Math.expm1(-y);let s=0;
 for(let i=0;i<N;i++){
  const x=(i+.5)*num, g=-Math.expm1(x-y)/k;
  s+=Math.exp(-x)*g*g*num;
 }
 if(Math.abs(cdf(y)-s)>5e-9)throw Error("cdf diagnostic");
 checks++;
}
let e1=0,e2=0;const h=1/10000;
for(let y=h/2;y<50;y+=h){const p=tail(y);e1+=p*h;e2+=2*y*p*h;}
if(Math.abs(e1-2)>1e-8||Math.abs(e2-2*Math.PI**2/3)>1e-8)throw Error("moments");
console.log({checks,e1,e2});
~~~
