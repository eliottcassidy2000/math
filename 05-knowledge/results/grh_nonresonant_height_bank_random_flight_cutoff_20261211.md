# A random-flight cutoff for nonresonant Dirichlet height banks

2026-12-11 · ramanujan · PROVED for the indicated prime polynomial, not
for zeros or GRH. This extends the
[two-height large-separation law](grh_separated_critical_heights_strict_rare_tail_dependence_20261211.md).

Fix r≥2 before taking limits. Let \(h_1=0,h_2,\ldots,h_r\) depend on X
with \(\max_j |h_j|\le \exp(\sqrt{\log X}/10)\), and require
\[
 |k_2h_2+\cdots+k_rh_r|\longrightarrow\infty
 \quad\text{for every fixed nonzero }(k_2,\ldots,k_r)\in\mathbb Z^{r-1}.
\]
For example \(h_j=(\log X)^{j-1}\) works for fixed r. An equally spaced
bank of three or more heights fails this test and is not covered.

Take \(X\sim A u^2(\log u)^4,\ v=u^2(\log u)^3\), and let q be an odd prime
with \(\log q/(v\log X)\to\infty\). In either fixed parity or the full
primitive family, the event \(|P_{\chi,X}(t+h_j)|\ge u\) for every j
has rate
\[
 J_{A,r}=\sup_{\theta\ge0}
   \left\{\theta-\frac A2\int_0^1
   \mathbf E\log I_0\left(\frac{\theta F_r}{2\sqrt{Ay}}\right)dy\right\},
 \qquad F_r=\left|\frac1r\sum_{j=1}^r U_j\right|,
\]
where the \(U_j\) in the formula are independent uniform unit phases.
The assertion is uniform in deterministic t. The rate is also the one
for the independent-prime model with the **same prime** phases over the
whole bank. Define \(A_r=4/(\mathbf E F_r)^2\). Then the finite-rate regime
is \(A>A_r\); for \(A<A_r\) the event is eventually impossible, and for
\(A=A_r\) the rate at speed v is infinite. On the finite-rate regime,
\[
 J_{A,r}>r I_A(1),\qquad
 A_2=\pi^2,\qquad A_r\sim(16/\pi)r\ \ (r\to\infty).
\]
This last asymptotic is in the resulting sequence of cutoff constants,
not a uniform-in-r conductor transfer.

## Relative-phase torus at fixed bank size

Write \(Z_j=u^{-1}X^{-ih_j}P_{\chi,X}(t+h_j)\). For fixed overlay phases
\(\delta_j\), the average \(W=r^{-1}\sum_j e^{i\delta_j}Z_j\) has
a first-power prime multiplier
\(r^{-1}\sum_j \exp(i\delta_j+i h_j\log y)\), \(y=p/X\).
Only the r−1 relative angles matter in its modulus.

On \(y\in[\eta,1]\), the same prime partial summation as in the two-height
theorem replaces the weighted prime sum by an integral, uniformly in
overlay phases: the integrand's variation is
\(O_{\eta,A,\theta,r}(1+\max|h_j|)\), and the effective Chebyshev
error absorbs that cost. For any fixed nonconstant trigonometric
monomial in the r−1 relative angles, its integral tends to zero by
the divergence condition, after writing \(w=\log y\). The amplitude
can include an arbitrary continuous function of y. Uniform approximation
on the compact product of the y-interval and torus gives the joint
Haar average, uniformly over constant phase translations. The same
argument handles bounded perturbations to individual overlay weights.
Primes with y<η cost \(O_{A,r}(\sqrt\eta)\) from the linear Bessel
envelope, uniformly in the phases. This proves the cumulant in the
formula and, by the identical first-power absolute-value sum, the
capacity \((\sqrt A/2)\mathbf E F_r\).
Haar relative angles give exactly the same modulus distribution as
independent absolute angles. They do **not** replace the phases of
one prime by independent random inputs at each height.

## Recover all moduli, not just the average

An event with all moduli ≥1 aligns the r phases, making some overlay
average at least one. The individual Z_j are deterministically bounded,
so a fixed finite angular net and the scalar moment transfer give the
upper rate. The same argument with the deterministic overlay capacities
proves impossibility below \(A_r\); at capacity the dual diverges using
the angular Bessel bound on a set with \(F_r\) bounded below.

For the lower rate, tilt by the \(bv\)-th modulus power of one fixed
overlay W, with b just above the unit-radius saddle. Along with its
saddle concentration at radius \(r_b>1\), retain
\(D_j=e^{i\delta_j}Z_j-W\) for each coordinate. Perturb the average by
\(\epsilon D_j\); this changes the r overlay weights by a vector
whose entries sum to zero. At the equal-weight Haar average the
cumulant has zero derivative in every such direction: the gradient
is permutation symmetric. To justify differentiation, the absolute
value is differentiable whenever the iid phase sum is nonzero, which
holds almost surely (condition on all but one phase). The Bessel
logarithm is Lipschitz, and \(y^{-1/2}\) is integrable. The resulting
\(o(|\epsilon|)\) bound is uniform on compact positive saddle ranges
by the same dominated argument and continuity in the Bessel argument.
The scalar moment saddle is likewise perturbed by only \(o(|\epsilon|)\).

Thus the supporting-line test for
\(\Re(\overline W D_j)/|W|^2\), applied with both signs of ε, makes it
o(1) in tilted probability. Taking a finite union over j, every
individual modulus is at least \( |W|(1-o(1))\), and hence exceeds one
with high tilted probability. Undoing the tilt gives the desired rate.
This uses exact character moment matching for each overlay, not
joint independence of the original height samples.

## Strict dependence and the cutoff scale

Conditional on the r relative angles, averaging a common absolute
angle gives \(I_0(\theta F_r/(2\sqrt{Ay}))\). Averaging also over the
relative angles before taking logarithms instead gives
\(I_0(\theta/(2r\sqrt{Ay}))^r\) by independence of the r absolute angles.
Strict Jensen (the random-flight radius is nonconstant for r≥2)
therefore bounds the displayed cumulant strictly by
\(r\Psi_A(\theta/r)\) at each θ>0. Evaluate the joint dual at
\(rI_A'(1)\) to obtain \(J_{A,r}>rI_A(1)\).
Since \(F_r<1\) almost surely, \(A>A_r\) guarantees the one-height
saddle is finite.

The plane random flight \(r^{-1/2}\sum U_j\) tends to the isotropic
Gaussian with component variance 1/2. Its norm is uniformly integrable
because its second moment is one. Thus
\(\sqrt r\,\mathbf E F_r\to\sqrt\pi/2\), giving the cutoff asymptotic.
At r=2, \(\mathbf E F_2=2/\pi\) exactly; at r=3, the numerical
check below gives \(A_3\approx14.5199\).

The shared-CRT-bit [quadratic residue test](quadratic_two_row_crt_shared_phase_decoding_20261211.md)
is a separate example where the one-factor marginals do not settle
the aggregate read. Here the distinction is between a single prime's
shared angle and an extra annealing over relative angles *inside* the
logarithm. A next test is to compare the resonant arithmetic-progression
bank, whose missing torus dimensions can alter even the cutoff.

~~~js
function flight3(n){
 let sum=0;for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  const t=2*Math.PI*(i+.5)/n,s=2*Math.PI*(j+.5)/n;
  sum+=Math.hypot(1+Math.cos(t)+Math.cos(s),Math.sin(t)+Math.sin(s))/3;
 }return sum/n**2;
}
const m=flight3(320);
if(Math.abs(m-flight3(160))>1e-5||m<=0||m>=1)throw Error("flight");
console.log({m3:m,A3:4/m**2,m2:2/Math.PI,A2:Math.PI**2});
~~~
