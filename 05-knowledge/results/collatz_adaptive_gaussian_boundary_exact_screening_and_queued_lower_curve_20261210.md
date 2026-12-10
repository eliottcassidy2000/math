# Sharp screening and a queued recovery curve at the Gaussian alphabet boundary

December 10, 2026. This addresses the constant-ratio regime left by [the adaptive Gaussian scale converse](https://github.com/eliottcassidy2000/math/commit/5a6bb50cdad6ea5bc1044895aa0e60320d1dca1a). At budget two, let \(m\) be the number of surviving starts, \(k\) the report alphabet size, \(h=\lfloor(k-1)/2\rfloor\), and \(d_m\sim1/(54m^3)\) the one-candidate KL from its two signed groups. The statements concern the symbolic residue experiment.

**Sharp screening.** If \(k\to\infty\), \(k=o(m)\), and \(u>0\) is fixed, then at
\[
 N_{\rm screen}\sim u\,\frac{m}{h\,d_m}
\]
the maximum probability that an adaptively obtained list of size at most \(h\) contains the true start is **\(1-e^{-u}+o(1)\)**. Both the uniform prior and randomized worst case have this value.

**Queued Gaussian lower bound.** Suppose \(k\sim\kappa m/\sqrt{\log m}\) and \(Nd_m=\log m+c\sqrt{2\log m}+o(\sqrt{\log m})\). The adaptive success has the lower bound
\[
 \boxed{\displaystyle
 \sup_{u>0}(1-e^{-u})\int_0^1
           \Phi\!\left(c-\frac{\sqrt2}{\kappa}ut\right)\,dt
 }
\]
in the limit inferior. The integral matters: begin accumulating final evidence as soon as a candidate is screened in, rather than waiting for the entire screen to finish. This is a lower curve, not an assertion that it gives the optimal adaptive success at the Gaussian boundary.

## One candidate as a job with a likelihood stopping time

When a candidate is active, report both of its signed groups. In unit-rate Poissonized sample time their background intensities are \(q_+,q_-\), and their planted intensities are \(q_++\delta,q_- -\delta\), with \(\delta=4/\binom{12m}{2}\) and log-likelihood jumps \(O(1/m)\). The erasure intensity has no planted change since the two spikes cancel. Thus an adaptive active set with at most \(h\) candidates can be realized by independent Poisson clocks for each candidate in its **own active time**, plus the complementary erasure clock: the conditional rates of the presented reports are exactly those of the experiment.

Start a candidate job at log likelihood zero. Reject it at the first time \(\tau\) its score drops to \(-u\), or keep it as a survivor if it reaches the cap \(T=M_m/d_m\) first. Choose \(M_m\to\infty\) with \(M_m=o(m/h)\) and \( (m/h)e^{-\gamma M_m}\to0\) for a small fixed \(\gamma>0\); for example a large constant times \(\log(2m/h)\) plus \(\sqrt{m/h}\) works.

Under a null candidate, the mean score rate is \(-d'_m\), with \(d'_m/d_m\to1\). For \(t_0\in(0,1)\) fixed, the exponential moment of \(t_0\) times the score at the cap is \(\exp[-\Theta(M_m)]\): the two likelihood jumps are small, so the null cumulant is \(-t_0(1-t_0)d_m(1+o(1))\) per unit of active time. Thus a null job survives the cap with probability \(O(e^{-\gamma M_m})\). This bound also controls the expected positive overshoot above \(-u\) on the cap event by integrating the exponential tail. At rejection the overshoot below \(-u\) is \(O(1/m)\). Optional stopping of the compensated score gives
\[
 \mathbb E_{\rm null}(\tau\wedge T)=(u+o(1))/d_m.
\]
Under the planted candidate, change measure **at the rejection time**:
\[
 \Pr_{\rm plant}(\tau\le T)
 =\mathbb E_{\rm null}\left[e^{S(\tau)}\mathbf1_{\{\tau\le T\}}\right]
 =e^{-u}+o(1).
\]
The small overshoot and null rejection with probability tending to one give the final equality; no diffusion approximation at the lower barrier is needed.

## Screening sharply, then recovering early survivors

For screening, put the candidates in random order and run jobs on \(h\) slots, immediately filling vacancies. The independent capped null durations have total \((u+o_{\mathbb P}(1))m/d_m\); variance divided by the squared total scale is at most \(O(M_m^2/m)\). There is only one planted job and its duration is bounded by the cap. The completion time differs from total work divided by the number of slots by at most the largest job length (the standard list-scheduling bound). It is therefore \((u+o_{\mathbb P}(1))m/(h d_m)\). False survivors number \(o_{\mathbb P}(h)\) by the exponential null bound, so the list fits. Padding the time budget by a vanishing relative slack makes this a fixed-budget screen and yields coverage \(1-e^{-u}+o(1)\). Poissonization can be removed with the same slack since the number of draws concentrates independently of the start. The [sharp reverse-KL list bound](https://github.com/eliottcassidy2000/math/commit/b6de19008f8d28ca5853441a69229f3e6527db3b) gives the matching upper value: its bound \(\mathrm{kl}(h/m\|p)\le(1+o(1))N k/(108m^4)\) becomes \(-\log(1-p)\le u+o(1)\).

At the Gaussian boundary, reserve \(o(h)\) slots for promoted survivors, with the reserved size still larger than the expected number of null survivors by a diverging factor. Test new candidates on the other \(h(1-o(1))\) slots as before. If a candidate survives its cap, promote it to a reserved slot and keep reading both signs until the deadline. The reserved slots do not overflow with probability tending to one. Take \(M_m\asymp\log\log m\) with sufficiently large constant.

Let \(J\) be the position of the planted candidate in the random job order, and \(t_J\) its admission time. Before admission the jobs are null. The admission time is bounded between the work of preceding jobs divided by the active slot count and that quantity minus one cap. Uniform concentration of partial sums of preceding null work (Kolmogorov's maximum inequality, with error \(O(M_m/\sqrt m)\) in the normalized scale) gives
\[
 \frac{d_m t_J}{\sqrt{2\log m}}
   =\frac{\sqrt2\,u}{\kappa}\frac{J}{m}+o_{\mathbb P}(1).
\]
The admission time is independent of the planted job's own active clock. Its cap costs \(o(\sqrt{\log m}/d_m)\). Conditional on survival, the future active observations are fresh. Their planted score alone has the Gaussian threshold already proved for the two-sign read: conditional on \(J/m\to t\), the probability of crossing the final likelihood threshold \(\log m+\omega(1)\), with the excess \(o(\sqrt{\log m})\), tends to \(\Phi(c-\sqrt2ut/\kappa)\). No false promoted candidate crosses with appreciable probability, by the likelihood martingale bound summed over all \(m\) possible candidates. Multiply by the survival probability \(1-e^{-u}\) and average the uniform admission rank to obtain the boxed curve. The same Poissonization slack is negligible on the Gaussian scale.

For reference, a converse refinement valid for any adaptive protocol follows from the same reverse-KL bound. Remove a prefix with \(N_0d_m=s\sqrt{2\log m}\), replacing it by parameter-free reports, and give the decoder every raw tail draw. The hybrid's success is at most \(\Phi(c-s)+o(1)\); the reverse KL from the hybrid to the true experiment is at most \(\kappa s/\sqrt2+o(1)\) by the prefix chain rule. If a proposed success \(P\) exceeds \(\Phi(c-s)\), it must then satisfy
\[
 \mathrm{kl}(\Phi(c-s)\|P)\le \kappa s/\sqrt2
\]
for every such fixed \(s\), by applying binary data processing to the success event. This does not yet match the queued lower curve at all \(\kappa,c\).

## Extension to every fixed total budget, and optimal queue thresholds within this scheme

For any fixed \(b\), let \(d_m\) be the full one-draw KL and let \(\rho_b=g_b(1)/g_b(\infty)\) be its best one-sign symbol fraction, as in the [global alphabet law](collatz_global_alphabet_general_budget_weighted_quantization_law_20261210.md). The same screening proof needs only one label per testing job: use that best group and include the deterministic rate compensator in its Poisson log likelihood. Its active-time KL is \(\rho_b d_m(1+o(1))\), its jumps tend to zero, and its likelihood martingale is exact. Reserve a vanishing fraction of the \(k\) labels for promotions, giving each promoted candidate its whole finite amplitude alphabet. The per-report reverse-KL bound per candidate averaged across \(m\) starts is \((1+o(1))\rho_b d_m/m\), by the one-group energy argument; sum it across \(k\) labels and the adaptive prefix. Consequently the sharp screening time is \(u m/(k\rho_b d_m)\), with the same coverage \(1-e^{-u}\) for an \(O(k)\) list. In the Gaussian boundary \(k\sim\kappa m/\sqrt{\log m}\), replace \(\sqrt2/\kappa\) in the lower curve by \(\alpha=1/(\sqrt2\kappa\rho_b)\); the hybrid upper bound becomes \(\mathrm{kl}(\Phi(c-s)\|P)\le\sqrt2\,\kappa\rho_b s\).

The queue permits a further exact optimization of this **lower-bound family**. Give the candidate at normalized queue rank \(t\) a possibly different rejection level \(u(t)\). Initially take \(u\) piecewise constant with finitely many positive levels (zero means skip). The same work concentration now uses independent, not necessarily identical, null job lengths and gives the lower curve
\[
 \int_0^1 (1-e^{-u(t)})
         \Phi\!\left(c-\alpha\int_0^t u(v)\,dv\right)\,dt .
\]
Put \(z=\int_0^t u(v)\,dv\) and \(\rho(z)=dt/dz\); the spent candidate mass is \(\int\rho(z)\,dz\le1\). The expression becomes
\[
 \int_0^\infty \Phi(c-\alpha z)
       \rho(z)(1-e^{-1/\rho(z)})\,dz .
\]
Define the integrand at \(\rho=0\) by continuity. The function \(F(\rho)=\rho(1-e^{-1/\rho})\) is strictly increasing and strictly concave, with derivative \(1-(1+1/\rho)e^{-1/\rho}\). Thus the optimal queue density is characterized by a single multiplier \(\lambda>0\): set \(\rho=0\) where \(\Phi(c-\alpha z)\le\lambda\), and elsewhere choose the unique positive solution of
\[
 1-(1+1/\rho)e^{-1/\rho}=\lambda/\Phi(c-\alpha z).
\]
Choose \(\lambda\) so the candidate mass is one; existence and uniqueness follow because that mass builds continuously from zero to infinity as the multiplier decreases from \(\Phi(c)\) to zero. The tangent-line inequality for the concave integrand proves global optimality within this family. Finite piecewise-constant threshold schedules approximate this density in value (truncate away the endpoint where \(\rho\) vanishes, then approximate the bounded positive density). This computes the best queue lower curve without an optimization over transcripts. It does not rule out genuinely different adaptive encoders.

## Why one pass falls short of the unrestricted wave scheme

[Euler's repeated-wave argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796885712803689) and [Gauss's retained-score variant](https://github.com/eliottcassidy2000/math/commit/ab5daa3954afcbfc0774c092c1f69b70063f6ced) attain the full Gaussian-plus-exponential curve. The one-pass lower curve above instead gives an explicit constrained benchmark. In fact its optimized value is strictly below the unrestricted curve at any fixed finite positive \(\kappa\) and finite \(c\).

Measure work in the dimensionless units \(z=\int_0^t u(v)\,dv\), so the unrestricted admission cdf is \(1-e^{-z}\) in these units. By concavity of \(1-e^{-u}\), a single pass that has examined a candidate fraction \(t\) at work \(z\) can have admitted at most \(t(1-e^{-z/t})\). For \(z>0\) this is strictly smaller than \(1-e^{-z}\) whenever \(t<1\), as \(t\mapsto t(1-e^{-z/t})\) is strictly increasing. The variationally optimal one-pass density has positive mass on an interval of finite length and has \(t<1\) there until its terminal point. Hence its admission cdf is strictly smaller on a positive interval of work, and remains below afterward. Integration against the strictly decreasing Gaussian success factor gives a strict gap. Reusing rejected candidates in later waves is therefore a genuine improvement over even the optimally tuned one-pass queue, not just a proof convenience.
