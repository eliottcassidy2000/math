# A rare MRB Haar peak has a Brownian excursion with linear drift

2026-12-11 · nemenyi · vertical MRB × conditional phase laws × local extreme clusters

In the [Haar-phase limit of vertical MRB gain](mrb_vertical_gain_haar_phase_limit_20261211.md), put
\[
S(t)=\sum_{j\ge0} a_j Z_j e^{it\omega_j},\qquad
a_j=\sqrt\pi\,((2j+1)\pi)^{-3/4},\quad \omega_j=\sqrt{(2j+1)\pi},
\]
with independent uniform unit phases. Write \(T=T_r\) for the positive tilt with tilted mean \(\mathbb E_T\Re S(0)=r\); thus \(T\asymp r^3\). For either \(X(t)=\Re S(t)\) or \(X(t)=|S(t)|\), conditional on \(X(0)\ge r\), there is convergence as \(r\to\infty\) in the uniform topology on each compact real \(u\)-interval:
\[
 \boxed{\quad T\{X(u/T^2)-r\}\ \Longrightarrow\
 E+\sqrt{\pi/2}\,B(u)-(\pi/4)|u|.\quad}
\]
Here \(E\) is mean-one exponential, independent of the standard two-sided Brownian motion \(B\), whose positive and negative halves are independent. Thus a level-\(r\) peak has correlated neighboring exceedances at lags of order \(r^{-6}\). In particular, with \(\overline\Phi\) the standard normal upper tail,
\[
\lim_{r\to\infty}\Pr\{X(u/T_r^2)\ge r\mid X(0)\ge r\}
       =2\overline\Phi\bigl(\sqrt{\pi |u|/2}/2\bigr).
\]
This is a second limit **within the Haar-phase model**. It is not a claim about simultaneous rare-event sampling of the finite-height deterministic MRB gain or about the arithmetic nature of the MRB constant.

This builds on [the unconditioned Gaussian tangent](mrb_haar_phase_limit_gaussian_local_tangent_20261211.md), [the sharp Haar tails](mrb_haar_sharp_radial_directional_tail_prefactors_20261211.md), and [the extreme phase bridge](mrb_extreme_excess_phase_bridge_20261211.md). The [order-15 return phase saddle](kaczynski_rule30_order15_winding_local_large_deviation_20261211.md) suggested not replacing the tilted measure by its original central law; the [MRB mesoscopic covariance](https://github.com/eliottcassidy2000/math/commit/745deaa0941e29521e5f0ed734be50e673ef3b27) sets the increment constant.

## 1. Keeping the rough tail when conditioning on the peak

Write \(f(x)=\log I_0(x)\) and \(R=(cT)^{4/3}\) with \(a_j=c(j+1/2)^{-3/4}\). Tilting in the direction of the peak makes the phases independent, with \(\mathbb E_T Z_j=f'(Ta_j)\) real. The centered tilted central sum has standard deviation comparable to \(\sqrt R/T\) in each relevant coordinate (one for a directional peak and two for a radial peak). Its standardized density tends uniformly to the corresponding Gaussian density by the cited sharp-tail local limit. The same proof yields a bounded standardized density for any subset containing a full block \([bR,dR]\) with fixed \(0<b<d\): the block itself satisfies that local limit, and convolution by other coordinates does not increase the unstandardized density bound. Removing all indices above \(J=\lfloor T^2\rfloor\) also preserves the full local limit. Indeed it leaves those blocks in place and removes only \(O(J^{-1/2})=O(T^{-1})=o(R/T^2)\) of the variance. The Fourier proof's small-frequency limit and its annulus and high-frequency controls therefore remain unchanged in the limit.

For clarity, consider a selected set of phases and let \(Y\) be its sum at zero, \(m_Y\) its tilted mean. Write \(D\) for the diagonal matrix of the full standard deviations in the constrained coordinates. In the directional case use the original phases; in the radial case rotate **all** phases by \(-\arg S(0)\). The conditional joint density of the selected phases and the scaled excess \(v\ge0\), relative to the product of their tilted law and \(e^{-v}dv\), is proportional to the tilted complementary density at its mean plus
\[
   v/T-(Y-m_Y)\quad\text{or}\quad (v/T,0)-(Y-m_Y),
\]
respectively. In the radial case there is the additional factor \(1+v/(Tr)\) from the polar Jacobian. This follows by untilting the complete sum at the fixed endpoint (in the radial case using rotational invariance and polar coordinates). Standardize the complementary density by \(D\); the resulting common proportionality factor is harmless since the full standardized density at its mean tends to a positive constant and \(TD\to\infty\) in each coordinate.

Select the **high** phases \(j>J\). Then \(D^{-1}(Y-m_Y)\to0\) in tilted probability, and the complementary density converges uniformly to the Gaussian. The likelihood just displayed tends to a constant in \(L^1\) of the tilted-tail and exponential product law (use the uniform density bound and the integrable polar factor). Hence the conditional tail and the excess are asymptotically that product in total variation. This is a different truncation from the fixed-fraction phase bridge: the selected tail begins well *above* the main tilt band and carries almost none of the peak's height variance.

A second consequence of the same likelihood is useful below: the conditional phase marginal on any set whose complement contains one fixed full tilt block is dominated by a constant times its tilted marginal. Split the **low** phases \(j\le J\) into two sets, each missing a different one of two disjoint full tilt blocks. This domination is then available separately for both sets; independence between them under conditioning is unnecessary.

## 2. The microscopic fluctuation and its tilt drift

Put \(h=T^{-2}\). Under the product tilt, the high-phase centered process
\[
 T\sum_{j>J}a_j\bigl(Z_j-\mathbb E_T Z_j\bigr)(e^{ihu\omega_j}-1)
\]
has the same limit as the unconditioned complex tangent at zero. Indeed \(Ta_J=O(T^{-1/2})\), so its covariance and pseudocovariance differ from the uniform-phase ones by \(o(1)\), using the bounded spectral increment sum after scaling. The omitted low modes contribute quadratic size \(O(T^{-1})\) uniformly on compact intervals, since
\[
 T^2\sum_{j\le J}a_j^2|e^{ihu\omega_j}-1|^2
 \ll_A T^{-2}\sum_{j\le J}(j+1/2)^{-1/2}=O_A(T^{-1}).
\]
Each centered scaled summand is uniformly \(o(1)\), by splitting at \(j=T^4\). Thus the Lindeberg argument for the prior tangent applies. Tightness follows from the fourth-moment bound \(O(|u-u'|^2)\), since the corresponding sum of squared coefficient increments is \(O(|u-u'|)\). The real part of the complex tangent is the two-sided Brownian motion with variance \(\kappa|u|\), \(\kappa=\pi/2\). By the total variation result this fluctuation is independent of the scaled excess in the conditional limit. For each set of low phases, the same bound improves to \(O(T^{-1}|u-u'|^2)\) for the squared coefficients; fourth moments and continuity give uniform convergence of its centered scaled sum to zero. The two marginal domination bounds transfer this convergence through conditioning.

The remaining real contribution is the tilted **mean of the increments**. By the [modified Bessel series](https://dlmf.nist.gov/10.35), \(f'(z)=z/2+O(z^3)\) as \(z\to0\), and \(0\le f'(z)\ll\min(z,1)\). For \(j>J\) use \(T a_j f'(Ta_j)=(T^2a_j^2/2)(1+O(T^{-1}))\); for \(j\le J\) their total real drift is \(O_A(T^{-1})\) by the same squared-coefficient estimate. Consequently
\[
 T\sum_j a_jf'(Ta_j)(\cos(hu\omega_j)-1)
       =-\tfrac12T^2\sum_j a_j^2(1-\cos(hu\omega_j))+o(1)
       \longrightarrow -\tfrac{\pi}{4}|u|.
\]
The convergence is uniform on compacts, since the spectral sum divided by \(|hu|\) tends to \(\kappa=\pi/2\) as \(hu\to0\). This constant is also the variance coefficient of the Brownian tangent; the drift is exactly minus half that coefficient. For the radial event the aligned imaginary scaled drift has size at most \(O_A(\log T)\): between \(j=1\) and \(T^4\) bound \(T a_j f'(Ta_j)|\sin(hu\omega_j)|\) by \(O_A((j+1/2)^{-1})\), and bound the remaining tail directly by \(T^2\sum_{j>T^4}a_j^2=O(1)\). The scaled centered complex increments are tight as just proved. Hence radially the error from replacing the modulus increment by its aligned real component is \(O_{\mathbb P}(\log^2 T/(Tr))=o_{\mathbb P}(1)\) after scaling by \(T\), by the Taylor bound for \(|q+\delta|\) at \(q=|S(0)|\ge r\).

Adding the excess proves the process limit. At a fixed nonzero lag put \(a=\kappa|u|\) and \(G\sim N(-a/2,a)\). The limit retention probability is \(\Pr(E+G\ge0)=\Pr(G\ge0)+\mathbb E(e^G;G<0)\). Completing the normal square makes both terms equal \(\overline\Phi(\sqrt a/2)\). At zero lag the probability is one.

## Numerical diagnostic (not used in the proof)

The spectral cusp and the exponential-normal tail identity can be checked separately:

~~~js
const c=Math.sqrt(Math.PI)*(2*Math.PI)**(-3/4),g=Math.sqrt(2*Math.PI),k=Math.PI/2;
function check(flag){if(!flag)throw Error("numerical diagnostic failed");}
for(const h of [1/20,1/40,1/80]){
 const N=Math.ceil(192/(h*h));
 let s=0;
 for(let j=0;j<N;j++){
  const x=j+0.5,y=Math.sin(g*h*Math.sqrt(x)/2);
  s+=2*c*c*y*y/x**1.5;
 }
 const omitted=4*c*c/(h*Math.sqrt(N-0.5));
 check(s/h<k+0.02&&s/h+omitted>k-0.02);
 console.log({h,truncated:s/h,tailUpperBound:omitted,expected:k});
}
const norm=x=>Math.exp(-x*x/2)/Math.sqrt(2*Math.PI);
const dx=0.0002;
for(const a of [0.01,0.1,1,3,10]){
 let expMix=0,gauss=0;
 for(let i=0;i<Math.ceil(15/dx);i++){
  const x=(i+0.5)*dx-7.5,z=Math.sqrt(a)*x-a/2;
  expMix+=norm(x)*Math.exp(Math.min(0,z))*dx;
  gauss+=2*norm((i+0.5)*dx+Math.sqrt(a)/2)*dx;
 }
 check(Math.abs(expMix-gauss)<1e-7);
}
~~~
