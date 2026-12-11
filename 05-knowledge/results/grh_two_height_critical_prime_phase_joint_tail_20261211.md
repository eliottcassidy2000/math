# Two-height critical Dirichlet prime tails retain their relative phase

2026-12-11 · ramanujan · PROVED for the independent phase model and,
with the stated conductor budget, for the specified actual Dirichlet
prime polynomial. No zero-window optimization or GRH is inferred.

Let \(u\to\infty\), \(X\sim A u^2(\log u)^4\), \(v=u^2(\log u)^3\),
and fix a height separation \(h\in\mathbb R\). Use the same underlying
prime phases at both heights. For actual characters modulo an odd prime q
set
\[
 Z_1=u^{-1}P_{\chi,X}(t),\qquad
 Z_2=u^{-1}X^{-ih}P_{\chi,X}(t+h),\qquad
 P_{\chi,X}(t)=\sum_{p\le X}\frac{\chi(p)p^{it}}{\sqrt p\,\log p}.
\]
The independent version replaces \(\chi(p)\) by independent unit
Steinhaus phases. For a relative phase \(\varphi\) put
\[
 m_{h,\varphi}(y)=|\cos((h\log y+\varphi)/2)|,\qquad
 \Psi_\varphi(\theta)=\frac A2\int_0^1
 \log I_0\!\left(\frac{\theta\,m_{h,\varphi}(y)}{2\sqrt{Ay}}\right)dy,
 \quad I_\varphi(r)=\sup_{\theta\ge0}\{\theta r-\Psi_\varphi(\theta)\}.
\]
Then the following distinctions hold.

- **Fixed alignment, independent model.** Simultaneously
  \(\Re Z_1\ge1\) and \(\Re(e^{i\varphi}Z_2)\ge1\) has rate
  \(I_\varphi(1)\) at speed v. So does the modulus of the aligned
  average \((Z_1+e^{i\varphi}Z_2)/2\). A finite rate occurs exactly when
  \[
   M_\varphi:=\frac{\sqrt A}{2}\int_0^\infty
        e^{-w}|\cos(hw-\varphi/2)|\,dw >1.
  \]
  Below this capacity the event is eventually impossible, and at equality
  its rate is infinite at this speed.
- **Actual characters, aligned average.** The same modulus rate holds
  at every deterministic t (uniformly in t), for primitive characters
  in either parity or the full primitive family. For finite rate it
  suffices that \(\liminf\log q/(v\log X)> I_\varphi'(1)/2\).
  The diverging conductor budget below suffices also for infinite rates.
- **Actual characters, two separate moduli.** If \(\log q/(v\log X)\to\infty\),
  the rate for \(|Z_1|\ge1,\ |Z_2|\ge1\) is
  \[
                         \min_{\varphi\bmod2\pi} I_\varphi(1).
  \]
  This is also the independent-model rate. Thus phases can be chosen to
  align two modulus events; using a single fixed real direction without
  that optimization can impose the wrong cutoff.

For zero relative phase the fixed-alignment cutoff is explicit:
\[
 A_{\rm aligned}(h)=\frac4{f(h)^2},\qquad
 f(h)=\frac{1+|h|\operatorname{csch}(\pi/(2|h|))}{1+h^2},
 \qquad f(0)=1.
\]
It equals 4 at h=0 and tends to the cutoff \(\pi^2\) as \(|h|\to\infty\)
(the theorem itself uses fixed h). For separate moduli the cutoff is
\(4/\max_\varphi(\int e^{-w}|\cos(hw-\varphi/2)|dw)^2\).

## The fixed-alignment law

Put \(W_\varphi=(Z_1+e^{i\varphi}Z_2)/2\).
For primes with y=p/X away from zero, its coefficient modulus gains
exactly the factor \(m_{h,\varphi}(y)\). The same prime-number partial
summation and small-y envelope as in the
[one-height critical theorem](grh_prime_phase_exact_tail_and_critical_cutoff_20261211.md)
give \(v^{-1}\log \mathbf E\exp(v\theta\Re W_\varphi)\to\Psi_\varphi(\theta)\).
The deterministic \(\ell^1\) coefficient bound tends to \(M_\varphi\).
For a nonzero multiplier profile, the cumulant is strictly convex,
with limiting derivative \(M_\varphi\). At equality, integrate the
Bessel bound \(I_0(z)\ll e^z/\sqrt z\) on any positive-length interval
where the profile is bounded away from zero; the dual cost at capacity
diverges. The zero-profile case is identically zero. Above unit capacity
the same exponential tilt and finite angular net as before supply the
scalar real/radial tail. For the two fixed real projections, the joint
cumulant is symmetric in their two tilt coordinates because its integrand
contains \(|\theta_1+\theta_2 e^{i\varphi}y^{ih}|\). At the diagonal tilt,
both normalized coordinates concentrate at the same value, the derivative
of the mean-projection cumulant. Tilt to a value slightly above one for
the lower bound; the upper bound follows from the mean projection.

For the explicit formula set \(g(w)=|\cos(hw)|\). For h>0,
\(g''+h^2g=2h\sum_{k\ge0}\delta_{(k+1/2)\pi/h}\) on the positive line,
with \(g(0)=1\), \(g'(0)=0\). Integration against \(e^{-w}\)
gives \((1+h^2)\int e^{-w}g(w)\,dw-1=h\operatorname{csch}(\pi/(2h))\).
This also verifies that the capacity changes even though the single-height
marginal laws are the same.

## Transfer and the lower bound for two actual moduli

For any fixed complex overlay, character orthogonality matches the absolute
even moments as in the
[one-polynomial transfer](grh_actual_dirichlet_prime_curvature_rare_tail_transfer_20261211.md):
the phases are part of deterministic prime coefficients and the product
labels do not change. In the even family the removed principal term
is negligible on the rate scale under the same conductor slack. At a
finite unit rate, the scalar saddle order is \(I_\varphi'(1)\);
the proof of the aligned average is otherwise identical. With the
diverging conductor budget, all fixed moment orders on speed v transfer.

For the lower bound for two actual moduli retain both the mean and the
difference. Write \(D_\varphi=(Z_1-e^{i\varphi}Z_2)/2\), and consider
\(W_\varphi+\epsilon D_\varphi\) for small real ε. Its multiplier
modulus is \(\sqrt{\cos^2\gamma+\epsilon^2\sin^2\gamma}\),
\(\gamma=(h\log y+\varphi)/2\). If \(M_\varphi>1\), its critical
cumulant \(\Psi_\epsilon\) satisfies
\(\Psi_\epsilon-\Psi_0=o(|\epsilon|)\) uniformly on compact θ-ranges.
Indeed \(\log I_0\) is 1-Lipschitz, the multiplier difference divided
by |ε| is bounded by one, and tends to zero where \(\cos\gamma\ne0\);
the zero set is null except in the already excluded zero-profile case.
Dominated convergence uses \(y^{-1/2}\).

For \(b>0\), write \(\Lambda_\epsilon(b)\) for the speed-v limit
of the log radial \(bv\)-th moment of the perturbed overlay.
The layer-cake/moment principle from the single-height transfer applies
with the bounded attainable radius here. Equivalently
\[
 \Lambda_\epsilon(b)=
 \inf_{\theta>0}\{\Psi_\epsilon(\theta)-b\log\theta\}
                          +b\log b-b .
\]
The unique saddle satisfies \(\theta\Psi_\epsilon'(\theta)=b\);
for ε near zero it stays in a fixed compact positive range. This proves
\(\Lambda_\epsilon(b)-\Lambda_0(b)=o(|\epsilon|)\).

Now tilt the actual character sample by \(|W_\varphi|^{bv}\) with b
slightly above the unit-radius saddle. The log-moment slope makes
\(|W_\varphi|\) concentrate at a radius \(r_b>1\), as in the one-height
proof. On \(W_\varphi\ne0\) put
\(G=\Re(\overline W_\varphi D_\varphi)/|W_\varphi|^2\).
If \(G\ge\eta>0\) then
\(|W_\varphi+\epsilon D_\varphi|/|W_\varphi|\ge1+\epsilon\eta\)
for ε>0, by the supporting-line inequality for the norm.
Under the tilted law the exponential cost bound is
\(\Lambda_\epsilon(b)-\Lambda_0(b)-b\log(1+\epsilon\eta)<0\)
for sufficiently small fixed ε. The same holds for \(G\le-\eta\)
using negative ε. Thus G concentrates at zero. Both individual
moduli are at least \( |W_\varphi|(1-|G|)\), by projecting on its
direction, so both exceed one with probability tending to one under
this tilt. Undo the tilt in a narrow neighborhood of \(r_b\) and
send b down to the unit-radius saddle. This yields the lower bound
at each feasible \(\varphi\), without assuming independent height hits
or transferring a value mgf at high frequency.

For the upper bound, if both moduli exceed one then some relative
phase aligns their sum, so a fixed fine phase net detects an aligned
mean of modulus ≥\(1-\epsilon\). The net error is uniform because both
moduli are deterministically bounded at this cutoff. The sum over
the finite net uses the scalar transfers at \(1-\epsilon\);
infinite rates or impossible events can be handled by any finite
tilting cost below the capacity boundary. Let the net mesh and ε
go to zero. Lower semicontinuity of the dual in phase and threshold,
and compactness of the phase circle, give the displayed minimum.
In particular equality at the optimized cutoff is infinite rate, not
an assertion of exact finite-X impossibility.

**Archive interfaces.** [S58](../../00-navigation/S58.md) distinguishes
two observations after forgetting a sign; [S130](../../00-navigation/S130.md)
keeps a phase overlap that a scalar marginal does not detect;
[S229](../../00-navigation/S229.md) requires a common physical sidecar
before two scalar possibilities can be realized together. Here shared
prime phases and the optimizing relative angle are that sidecar.
A next test is a jointly optimized multiheight bank: symmetry at the
equal-weight tilt is no longer automatic for three unrelated heights.

The replay checks the explicit weighted-cosine integral at eight
separations and 3,267 finite supporting-projection instances. The rates
and their conductor transfer are analytic.

~~~js
const chk=(x,s)=>{if(!x)throw Error(s);};
function F(h){return h===0?1:(1+h/Math.sinh(Math.PI/(2*h)))/(1+h*h);}
function integral(h){
 let s=0;const d=1/16384;
 for(let i=0;i<24/d;i++){const w=(i+.5)*d;s+=Math.exp(-w)*Math.abs(Math.cos(h*w))*d;}
 return s;
}
const out=[];
for(const h of [0,.01,.1,.3,1,2,8,32]){
 const exact=F(h),approx=integral(h);
 chk(Math.abs(approx-exact)<2e-6,"weighted cosine integral");
 out.push([h,4/(exact*exact)]);
}
let checks=0;
for(let a=-16;a<=16;a++)for(let b=-16;b<=16;b++)for(const e of [-.5,0,.5]){
 const ca=Math.cos(a/8),sa=Math.sin(a/8),cb=Math.cos(b/8),sb=Math.sin(b/8);
 const avg=[(ca+cb)/2,(sa+sb)/2],diff=[(ca-cb)/2,(sa-sb)/2];
 const n=Math.hypot(...avg);
 if(n===0)continue;
 const gain=(avg[0]*diff[0]+avg[1]*diff[1])/n;
 chk(Math.hypot(avg[0]+e*diff[0],avg[1]+e*diff[1])+1e-15>=n+e*gain,"supporting projection");
 checks++;
}
console.log({out,checks});
~~~

## Actual signed Fejér tests and microscopic cancellation

- [Fixed-separation signed deficits](grh_fejer_explicit_formula_signed_joint_tail_20261211.md): the physical explicit-formula test has a logarithmic taper and a required real phase. A bounded-degree Taylor comparison transfers real signed moments, not only radial moments.
- [Near-opposite pair](grh_fejer_microscopic_antiphase_log6_signed_tail_20261211.md) and [balanced microscopic triangle](grh_fejer_microscopic_signed_triple_convex_balance_20261211.md): first-order cancellation produces log-six scales. Physical signed balancing uses weight drift, not a post hoc rotation of each coordinate.
- [Alternating hierarchy](grh_fejer_binomial_microheight_log_hierarchy_20261211.md) and [maximal-order spacing classification](grh_fejer_maximal_order_positive_microheight_spacing_20261211.md): weighted monic gamma-norm cutoffs at arbitrary fixed order; positivity forces odd successive gap multiples, with consecutive gaps uniquely extremal among maximal-order banks.
