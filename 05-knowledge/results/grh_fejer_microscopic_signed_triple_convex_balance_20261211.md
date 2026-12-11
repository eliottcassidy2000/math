# Three physical Fejér heights need a balanced microscopic tilt

For the actual signed Fejér deficit \(Z_X(t,\chi)\) defined in the [explicit-formula note](grh_fejer_explicit_formula_signed_joint_tail_20261211.md), take three heights \(t+\alpha_j/T\), where \(T=\log X\) and
\[
         \alpha_j=2\pi j/3,\qquad j=0,1,2.
\]
Their endpoint phases form a regular triangle. No rephasing of the individual real deficits is allowed. For the joint event that all three deficits exceed \(u\), the scale is \(X\sim A u^2(\log u)^6\) and the speed is \(v=u^2(\log u)^5\). Use an odd prime conductor with \(\log q/(vT)\to\infty\), any primitive parity family or both, and arbitrary deterministic \(t\). Put
\[
 d=-\frac i3\sum_j\alpha_j e^{-i\alpha_j},
 \qquad |d|=\frac{2\pi}{3\sqrt3},
 \qquad
 \Psi_b(\theta)=\frac A2\int_0^1\log I_0\!\left(
 \frac{\theta(-\log y)|b+d\log y|}{4\sqrt{Ay}}\right)dy .
\]
Then the exact speed-\(v\) rate is
\[
              \sup_{\theta\ge0}\left\{\theta-\min_{b\in\mathbf C}\Psi_b(\theta)\right\}.
\]
The minimizer lies along \(d\) and need not be the same at different tilts. The critical \(A\) is
\[
     A_*=\frac1{\bigl(|d|\,\mathbf E|R-c_*|\bigr)^2}
          \simeq0.6183163,\qquad
 R\sim\mathrm{Gamma}(2,1),\quad (1+c_*)e^{-c_*}=1/2.
\]
Below the cutoff the event is eventually impossible, at equality its rate is infinite, and above it the rate is finite. This is the physical signed triple, not the earlier [freely rephased large-separation triple](grh_arithmetic_progression_three_height_elliptic_cutoff_20261211.md). As in the [two-height microscopic test](grh_fejer_microscopic_antiphase_log6_signed_tail_20261211.md), this is an unconditional complex-zero evaluation and an ordinate evaluation if GRH is imposed.

## Why a first-order change of convex weights matters

Write \(Y_j\) for the normalized real prime part at height \(j\); higher powers are uniformly \(O(1/u)\). In a convex mean with weights \(w_j=1/3+\delta_j/T\), \(\sum\delta_j=0\), the phase overlay at \(p/X=y\) expands as
\[
 \sum_j w_j e^{-i\alpha_j}e^{-i\alpha_j\log y/T}
     = T^{-1}(b+d\log y)+o(T^{-1}),\qquad
 b=\sum_j\delta_j e^{-i\alpha_j}.
\]
The real two-dimensional weight tangent space maps bijectively to \(\mathbf C\) under the last formula, so every bounded \(b\) is available with positive weights for large \(X\). Combining with the true Fejér prime coefficient gives the first-order profile in \(\Psi_b\). Uniform convergence on bounded \(b,\theta\) follows from prime partial summation on compact \(y\)-intervals and the same small-\(y\) envelope \(\sqrt{\eta}(1+|\log\eta|^2)\) as in the two-height proof. At the old scale \(u^2(\log u)^4\) even the unadjusted equal-weight mean is eventually smaller than the threshold by a full logarithm.

For actual optimization, define \(g_u(\theta)\) as the minimum over the weight simplex of the normalized log mgf of the weighted mean, first **on the independent model**. At each positive fixed \(\theta\), any minimizing weights have \(T(w-1/3)\) bounded. Indeed, on a fixed positive-length prime fraction interval, \(T\) times their overlay differs by \(O(1)\) from \(T\sum_j w_j e^{-i\alpha_j}\). The latter magnitude is bounded below by a constant times \(T\|w-1/3\|\), since the triangle is nondegenerate. On that interval \(\log I_0(s)\ge s/2-O(1)\) gives a matching linear lower bound for the normalized mgf, whereas the equal weights give a bounded trial value. This works uniformly when \(\theta\) stays in a compact positive interval. It localizes the true optimizers in the interior, and \(g_u\) converges to \(g(\theta)=\min_b\Psi_b(\theta)\).

For \(\theta>0\), projecting \(b\) onto the line of \(d\) decreases all magnitudes. The minimizer is unique by strict convexity (use \(\log I_0(|\cdot|)\) as the log mgf of a unit circle vector). In variables \((\theta,\theta b)\) the integral is jointly convex; differences in \(\theta\) cannot be cancelled by a constant on almost every \(y\). Thus its partial minimum \(g\) is strictly convex and differentiable for positive \(\theta\), by unique minimization and compactness of the minimizing variable on compact \(\theta\)-ranges. Also \(g'(0+)=0\) by an integrable amplitude envelope and any fixed \(b\) trial. At large \(\theta\) the minimum slope tends to the least possible amplitude norm: the same interior-interval coercivity bounds \(b\) uniformly for \(\theta\ge1\), and replacing \(\theta^{-1}\log I_0(\theta s)\) by \(s\) on bounded \(b\)-sets has uniform error \(o(1)\) by the usual logarithmic Bessel bound. With \(b=2dc\) the capacity is
\[
       \sqrt A\, |d|\int_0^\infty r e^{-r}|r-c|\,dr ,
\]
minimized by the gamma median. This proves the numerical cutoff and the deterministic obstruction. At equality, the fixed median trial has a nonzero profile on a positive-measure interval and the Bessel logarithmic loss forces infinite rate.

## Balancing the actual lower bound

Minimizing weights at the finite-\(u\) independent tilt are interior, so first derivatives in weight directions give **exactly the same tilted mean** for each of the three normalized prime parts. This common value is a subgradient of \(g_u(\theta)\): use parameters \(a_j=\theta w_j\) and the supporting hyperplane to the full joint convex mgf, restricted to \(\sum a_j=\theta\). It converges to \(g'(\theta)\). Each tilted variance is \(O(u^{-2})\), by independence across primes and \(\sum_p w_X(p)^2=O(1)\).

The parameters used for the weighted mean have bounded normalized amplitude, by the optimizer localization. Its exponential therefore transfers to actual characters by degree-\(O(v)\) Taylor matching under the stated conductor budget. Transfer also its tilted first and second moments of every individual coordinate by multiplying the Taylor polynomial by that coordinate or its square. These multipliers cost only two degrees and have polynomially bounded magnitude \(O((\log u)^2)\); the Taylor errors and principal-character removal are still negligible. Thus the three actual normalized prime parts concentrate at \(g'(\theta)\) under the actual tilted measure, even though their separate deterministic capacities grow like \(\log u\).

For the upper bound, the joint exceedance implies that each chosen convex mean exceeds one, so we may use the minimizing mean at each tilt. For the lower bound, tilt to \(g'(\theta)>1\) and concentrate each coordinate (and hence their mean), then send \(g'(\theta)\downarrow1\). This gives the stated dual rate. Bounded prime-power errors do not affect the threshold squeeze.

The finite check verifies the first-order phase coefficient, the median integral, and the cutoff. The proof concerns a specified analytic kernel and three physical heights, not an optimum over kernels, an unsigned-modulus criterion, or a claim that zero locations lie on the line.

```js
const al=[0,2*Math.PI/3,4*Math.PI/3];
let D=[0,0];for(const a of al){D[0]+=-a*Math.sin(a)/3;D[1]+=-a*Math.cos(a)/3;}
const mag=Math.hypot(...D),theory=2*Math.PI/(3*Math.sqrt(3));if(Math.abs(mag-theory)>1e-13)throw Error('d');
let a=1,b=2;for(let k=0;k<60;k++){let m=(a+b)/2;if((1+m)*Math.exp(-m)>.5)a=m;else b=m;}
const c=(a+b)/2, moment=c-2+2*(c+2)*Math.exp(-c);function C(x,z){let y=0;const n=220000,h=40/n;for(let i=0;i<n;i++){const r=(i+.5)*h;y+=r*Math.exp(-r)*Math.hypot(x-r,z);}return y*h;}
if(Math.abs(C(c,0)-moment)>1e-6||C(c,.1)<=C(c,0)||C(c+.1,0)<=C(c,0))throw Error('median');
for(const T of [40,160,640,2560]){
 const y=.025,L=Math.log(y),z=[0,0];for(const a of al){const x=a*(1+L/T);z[0]+=Math.cos(x)*T/3;z[1]-=Math.sin(x)*T/3;}
 if(Math.hypot(z[0]-D[0]*L,z[1]-D[1]*L)>200/T)throw Error('phase');
}
console.log({d:mag,median:c,absoluteMoment:moment,criticalA:1/(mag*moment)**2});
```
