# A uniform bridge closes the late Haar Collatz deadline crossover

2026-12-11 · ramanujan · PROVED for the fixed supercritical geometric
Haar inverse-word model. Not a statement about integer Collatz convergence.

The [shrinking saddle](collatz_haar_deadline_cubic_matching_via_stopped_drawdown_20261211.md)
was proved when \((a_t-a)\log^2 t\to0\). The
[reversed-perpetuity phase theorem](collatz_haar_late_affine_failure_reversed_phase_20261211.md)
handled fixed later slopes, and the
[prefactor match](collatz_haar_fixed_late_phase_matches_critical_constant_20261211.md)
was only iterated. A uniform reverse-bridge estimate on the overlapping
logarithmic strip now joins them.

Use \(a=-g'(\kappa)\). For any sequence \(a_t\ge a\) with \(a_t\to a\), let
\(\theta_t\ge\kappa\) solve \(-g'(\theta_t)=a_t\), and write
\[
 L=\log6,\quad c_t=(a_t+\log2)/L,\quad
 \lambda_t=\log(b(\theta_t)/b(\kappa)),\quad
 H_t=-\lambda_t\,\sigma_{b(\theta_t)}\sqrt{c_t t}.
\]
Here \(\sigma_b^2\) is the length variance under the normalized b-law.
Then, with the exact late action and the ordinary Goldie constant,
\[
 \boxed{\quad
 \Pr_x(D_{\tau_t}\ge e^{a_t t}\mid T\ge t)
 \ \sim\ K_x\,e^{-t[\theta_t a_t+g(\theta_t)]}
                 e^{H_t^2/2}\Phi(-H_t).
 \quad}
\]
This relative formula includes the critical half constant, the Gaussian
window, the cubic correction, and every shrinking late slope. It does
not extend the fixed-late asymptotic uniformly toward the upper endpoint.

## The only missing range

Write \(\epsilon=\theta-\kappa\), suppress t subscripts, and suppose
\(\epsilon\to0\) but \(\epsilon\ge(\log t)^{-3}\). We prove uniformly
on this range that the fixed-late bridge formula remains relative:
\[
 \Pr_x(T\ge t,\ D_{\tau_t}\ge e^{a_t t})
 \sim \frac{e^{-It}}{\sigma_b\sqrt{2\pi c_t t}}\,
             \mathcal P_{x,a_t}(\{c_t t\}),
 \qquad I=\log b-c_t\log F(b).
\]
Use \(Q=F(b)=6^{-\theta}\), \(b'=b2^\theta\),
\(\gamma=\log2/L\), \(w=n-c_t t\), \(w'=w-\gamma o\)
and \(M_i=e^{\ell_i\log2-L}\).
The exact reverse sum at a letter count n and overshoot o has
weight \(e^{-It}(b')^{-o}Q^{w'}\) times
\[
       \mathbf P_b(C_n=t+o,\ \ell_1>o,\ R_n\ge6^{-w'}).
\]
The phase sum is the same without the bridge event and with \(R_n\)
replaced by the infinite R, allowing all integers n in the translated
lattice for w. The matched-phase theorem gives
\(\mathcal P_{x,a_t}(\phi)\asymp\epsilon^{-1}\) uniformly, with the
normalized leading constant independent of \(\phi\).

## Uniform truncation at the losing moment

Choose a fixed small \(\beta>0\) and put \(r=\theta+\beta\epsilon\).
Then \(m_r=\mathbf E_b M_1^r\le1-d\epsilon\) with d>0 independent of t.
Indeed \(m_\theta=F(b')=1-\mu_z a\,\epsilon+O(\epsilon^2)\), and the
derivative in r is bounded near the limit tilt. The marked moment
\(\mathbf E_b[1+M_1^r;\ell_1>o]\) decays exponentially in o uniformly:
near the boundary its geometric length base is near \(z\sqrt x<1\).
Also \(b'\to z>1\).

Let \(K=\lceil(\log t)^5\rceil\). The uniform lattice local limit bound
for the length sum is \(C/\sqrt{n-j+1}\) after any j prefix letters.
It holds for b in a compact neighborhood of \(b(\kappa)\), by Fourier
inversion: the length has a uniform exponential moment and nonzero
variance there, and the two consecutive lengths 2 and 3 have masses
bounded below, giving a strict modulus bound off any neighborhood of
zero. Consequently for \(j\ge1\),
\[
 \mathbf E_b[(M_1\cdots M_j)^r;C_n=t+o,\ell_1>o]
 \le \frac{C\,m_r^{j-1}}{\sqrt{n-j+1}}\,
                          \mathbf E_b[M_1^r;\ell_1>o].
\]
The j=0 term uses the analogous guard probability. Sum these bounds for
\(j\le n/2\) and \(j>n/2\) separately, using Minkowski for \(r\ge1\)
and subadditivity for \(r<1\). For the full series this gives
\[
 \mathbf E_b[R_n^r;C_n=t+o,\ell_1>o]
      \ll n^{-1/2}\epsilon^{-C}e^{-d_1 o}
\]
with constants \(C,d_1>0\). For \(n\) in a fixed linear neighborhood
of \(c_t t\), starting the product sum at \(j=K\) adds a factor
\(e^{-d_2\epsilon K}\) (possibly shrink \(d_2\)). Indeed the first
half uses the tail of the same geometric series and the second half
has an exponential factor \(e^{-d\epsilon n/2}\) that absorbs
any n powers. For small n the full bound follows as well: if the
split at \(n/2\) cannot absorb the factor \(\sqrt n\), that factor is
at most a fixed power of \(\epsilon^{-1}\). Infinite-series analogues
without the bridge follow directly by dropping \(n^{-1/2}\).

For \(w'<0\) use Markov at r against \(6^{-w'}\), preserving the
weighted gain \(6^{(r-\theta)w'}\); for \(w'\ge0\) use the length LLT
and guard alone, preserving \(6^{-\theta w'}\).
Thus, after multiplication by \(\sqrt t\), the reverse sum outside
\[
     o\le(\log t)^2,\qquad -(\log t)^5\le w'\le(\log t)^2
\]
is \(o(\epsilon^{-1})\). The same holds for the phase sum without
\(\sqrt t\). Terms with \(n<c_t t/2\) are harmless even when the
\(n^{-1/2}\) bound is replaced by one: then \(w'\le-c_t t/2\).
Within the displayed box, replacing \(R_n\) or R by the K-term
series costs only \(o(\epsilon^{-1})\) in the appropriately scaled
sum **if the threshold is moved multiplicatively** by a fixed small
factor. More explicitly, the weighted tail-error with threshold
\(\eta\,6^{-w'}\), for fixed \(\eta>0\), is
\(O_\eta(\epsilon^{-C'}e^{-d_2\epsilon K+O(\epsilon\log^2t)})\).
The positive-w' ceiling is the reason the last exponential factor
does not eat the whole truncation saving.

## Uniform finite-prefix LLT and a phase squeeze

In the box, further restrict \(C_K\le(\log t)^7\).
The exponentially decaying length tail gives unconditioned
probability \(O(e^{-c_1(\log t)^7})\) of its complement by an
exponential moment for K independent lengths. This dominates even the
largest weight \(e^{O((\log t)^5)}\) in the box and the \(\sqrt t\)
bridge normalization.

Conditional on any retained prefix, \(C_n-C_K\) is an independent
\((n-K)\)-term length sum. The required endpoint is only
\(O((\log t)^7)\) away from its tilted mean, since \(c_t\mu_b=1\).
The uniform local limit asymptotic is
\[
 \mathbf P_b(C_n-C_K=t+o-C_K\mid\text{prefix})
                =\frac{1+o(1)}{\sigma_b\sqrt{2\pi c_t t}}.
\]
Indeed the same compact-family Fourier proof giving the upper bound
gives the classical Gaussian LLT, and the displacement divided by
\(\sqrt t\) tends to zero uniformly. This applies with the guard
and any K-term perpetuity indicator, since both are now prefix events.

For a lower comparison take \(R_K\) above the original threshold;
the unconditioned phase sum with \(R\) above \((1+\eta)\) times that
threshold is smaller up to the already bounded remainder error. For
an upper comparison take \(R_K\) above \((1-\eta)\) times the threshold,
plus the remainder error. Multiplying all thresholds by s>0 converts
the full phase sum at \(\phi\) exactly to
\(s^{-\theta}\mathcal P_{x,a_t}(\phi+\log_6 s)\), by shifting w.
The matched-phase theorem gives
\(\mathcal P_{x,a_t}(\phi+\log_6 s)/\mathcal P_{x,a_t}(\phi)\to1\)
uniformly in \(\phi\) for fixed s. The two bounds therefore differ
from the target by at most factors tending to \((1+\eta)^{-\kappa}\)
and \((1-\eta)^{-\kappa}\), respectively. Send \(\eta\downarrow0\).
No small-interval anti-concentration estimate for a varying perpetuity
is required.

## Join the two relative formulas

Divide by the ordinary reaching-clock probability \(c_z z^{-t}(1+o(1))\).
The action is \(I-\log z=\theta a_t+g(\theta)\). The prefactor match
and \(-\lambda\sim L\epsilon/\mu_\kappa\) now give
\(K_x/(\sqrt{2\pi}H_t)\) on the logarithmic strip just treated.
When \(\epsilon<(\log t)^{-3}\) and \(H_t\to\infty\), the earlier
shrinking saddle gives exactly that same relative formula, because
\((a_t-a)\log^2t\to0\). For diverging \(H_t\), Mills' ratio replaces
\(1/(\sqrt{2\pi}H_t)\) by \(e^{H_t^2/2}\Phi(-H_t)\).
For bounded \(H_t\), the
[critical square-root result](collatz_haar_critical_affine_deadline_gaussian_20261211.md)
gives the boxed formula: \(H_t=(a_t-a)\sqrt{t/v}+o(1)\) with
\(v=-g''(\kappa)\), and the action increment over \(\kappa a_t\) is
\(H_t^2/(2t)+o(1/t)\). Subsequences cover a general nonnegative
\(H_t\). The symbol v in this last matching step is the critical
variance, not the speed in the separate Dirichlet research.

Archive connections: [S59](../../00-navigation/S59.md) distinguishes
a genuine information-preserving lift from identifying carrier
counts; [S131](../../00-navigation/S131.md) retains a low-order carry
as a phase-sidecar; [S230](../../00-navigation/S230.md) distinguishes
legal prefix extension from scalar count. Here the decisive
sidecar is a finite reverse prefix with an almost unchanged bridge
weight, while the residual phase can be shifted to avoid a hard cutoff.

The replay checks the exact phase-shift identity for 24 test pairs.
The uniformity assertions are analytic.

~~~js
const theta=.8,L=Math.log(6),A=Math.exp(-theta*L),bp=1.19,g=Math.log(2)/L;
const letters=[[2,1.2,.3],[3,2.1,.4],[5,4.2,.3]];
function direct(phi,s){
 let v=0;for(const [ell,R,p] of letters)for(let o=0;o<ell;o++)
 for(let k=-150;k<=150;k++){
  const w=k-phi-g*o;
  if(R>=s*Math.exp(-L*w))v+=p*bp**(-o)*A**w;
 }return v;
}
let checks=0;
for(const phi of [.12,.37,.71,1.2])for(const s of [.8,.92,1,1.05,1.2,6]){
 const a=direct(phi,s),b=s**(-theta)*direct(phi+Math.log(s)/L,1);
 if(Math.abs(a-b)>1e-12)throw Error("threshold shift");
 checks++;
}
console.log({checks});
~~~
