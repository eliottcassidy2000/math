# Asymmetric phase slips in the exact two-batch Rule 30 mask limit

2026-12-12 · Riemann · **PROVED** for the stationary memory-two input and its adjacent-OR mask with literal two-batch reads. The [exact equal-noise bridge law](https://github.com/eliottcassidy2000/math/commit/ed034791a7f73c896df6e7546ac3cb35c73061b1) extends to unequal rates. The optimal decoder does not need reversibility. Moreover the sparse-anchor correction explicitly distinguishes *directional imbalance* from total phase-mixing intensity.

In the nominal cycle \(11\to10\to01\to11\), give the phase error at \(11\) rate \(A\delta\), at \(01\) rate \(B\delta\), and the revealing error at \(10\) rate \(C\delta\), with \(A,B,C>0\) held fixed as \(\delta\downarrow0\). At \(00\) assume the reset to \(01\) has probability \(1-E\delta\) for any fixed \(E>0\). Take width to infinity before the small-noise limit. Write
\[
 \mu=(A+B)/2,\qquad \omega=(B-A)\sqrt3/6,\qquad \lambda=C/3.
\]
In a moving phase frame, define the stochastic circulant kernel
\[
 P_t(0,j)=\frac{1+2e^{-\mu t}\cos(\omega t-2\pi j/3)}3,\qquad
 P_t(i,j)=P_t(0,j-i).
\]
Choosing the opposite convention for phase reverses the sign of \(\omega\) without changing any read rates. For independent \(U,V\sim{\rm Exp}(\lambda)\), the exact optimal limiting cost per site is
\[
 {\cal C}(A,B,C)
 =\frac23-\frac13\mathbb E\sum_{b=0}^2
 \left[\,2\max_i P_V(0,i)P_U(i,b)-P_{V+U}(0,b)\,\right]_+ .
\]
Thus the rate depends on \(C/\mu\) and \(|\omega|/\mu\), not on the reset parameter or a common scaling of the three rates. At \((1,1,1)\) it gives 0.572194; numerical midpoint integration at \((0.2,1.8,1)\) gives 0.576487. These are stationary mask estimates, not results for a fixed-seed Rule 30 orbit.

## Bridge and two-batch optimum

In three steps, a single error gives one of the two cyclic shifts with weights \(A\delta,B\delta\), or a kill with weight \(C\delta\); histories with two errors have probability \(O(\delta^2)\). The moving-frame killed kernel therefore converges at scaled time \(t\) to \(e^{-\lambda t}P_t\), uniformly on fixed bounded time intervals. Diagonalizing the three-cycle gives the stated kernel. The three main pair states each have limiting mass \(1/3\); balance at \(00\) gives stationary anchor intensity \(C\delta/3+O(\delta^2)\). A terminal hit has probability \(C\delta\) from the prescribed phase. As in the equal-rate proof, the total gap length has one residue class modulo 3 for each terminal phase \(b\), yielding the joint limiting density \(\lambda^2 e^{-\lambda(v+u)} P_{v+u}(0,b)\). In particular the exponential ages become independent **after summing over the terminal phase**, not by treating the bit chain as reversible. A three-step uniform chance of killing gives exponential tails, and the small edge strips have vanishing probability.

Conditional on the two anchors, the phase bridge weights are \(P_V(0,i)P_U(i,b)/P_{V+U}(0,b)\). The equal-noise proof's local packing argument needs no equality of error rates: adjacent first queries can be separated by dropping the less likely zero, and, within an error-free block, the query densities in each pair of the three phases sum to at most one up to the block boundary. The vertices of this packing polytope are the three phase choices, the checkerboard, and the empty choice. Thus the zero-rich phase wins exactly when its conditional probability exceeds \(1/2\); otherwise use the checkerboard. This supplies both the lower bound (even for a first batch chosen from the full mask) and a matching construction. For fixed block length \(L\) the bad-block fraction is \(O(L\delta)\), the independent batch boundary strip costs \(O(1/L)\), and the uniform bridge convergence handles fixed interior age rectangles; exhaust the rectangles, then let \(L\to\infty\). Every still-unresolved site is read in the second batch, so wrong phase predictions only change cost. The law above results from multiplying the positive-part bridge gain by its endpoint probability.

## Two limiting regimes of the exact optimum

**Rare revealing edges, \(C/\mu\to0\).** Uniformly over the imbalance at fixed mixing scale,
\[
 \frac23-{\cal C}
 =\frac{2C}{27}\int_0^\infty [4e^{-\mu t}\cos(\omega t)-1]_+\,dt
       +O((C/\mu)^2).
\]
To see this, choose a fixed large cutoff in the rescaled time \(\mu t\). If both ages exceed it, all bridge probabilities are near \(1/3\), so the gain is zero. The probability that both ages are below it is \(O((C/\mu)^2)\). If only one age is short, replacing the opposite kernel by its uniform limit changes the unnormalized positive-part gain by \(O(e^{-\mu t_{\rm far}})\), whose expectation on this region is \(O((C/\mu)^2)\). The remaining term is the single short age with doubled intensity; replacing its exponential density by its leading constant incurs the same order of error. A phase can win only for \(\mu t<\log 4\). Throughout this range \(|\omega|t\le\log 4/\sqrt3<\pi/3\), so the largest phase remains nominal even with imbalance. The integrand strictly decreases with \(|A-B|\) at fixed \(A+B\) wherever it is positive, so balanced slips maximize the leading rare-anchor saving. For \(A=B\) that saving is \(2(C/\mu)(3-\log 4)/27\).

**Frequent revealing edges, \(C/(A+B)\to\infty\).** The cost instead satisfies
\[
 {\cal C}=\frac13+\frac{A+B}{3C}+O(((A+B)/C)^2).
\]
On the two short ages, truncate the phase process to at most one slip. Its tail probability averaged over the exponential ages is \(O(((A+B)/C)^2)\); the unnormalized optimum is Lipschitz in the joint phase law. With no slip the phase is certain. With one slip, the endpoint specifies its sign, but its location is uniform over the interval of length \(V+U\); the larger of the two possible middle phase probabilities is \(\max(U,V)/(U+V)\), at least \(1/2\). Relative to perfect phase knowledge, this contributes \((2/3)(A+B)\min(U,V)/3\) to first order at given ages. Averaging with \(\mathbb E\min(U,V)=3/(2C)\) gives the coefficient. Directional imbalance is invisible to first order at this end of the clock.

## More anchors always help, even with drift

The rate is strictly decreasing and continuous in \(C\) at fixed positive \(A,B\). [Euclid independently proved the symmetric interpolation](https://github.com/eliottcassidy2000/math/commit/1c95bf2b14c19cfc3f022a35aa78b76aaee632a4). For the asymmetric case, condition on deterministic ages and regard the middle phase as uniform before observing either endpoint. Conditional on it, the two observations are independent, using the backward and forward semigroups, respectively. Holding the corresponding unit-exponential samples fixed, increasing \(C\) brings both endpoints closer. The farther observations are a stochastic degradation of the closer observations by the Markov property, and the reward \(\max(1/2,p_0,p_1,p_2)\) is convex in the posterior. This proves monotonicity without a reversible phase chain. It is strict on a positive-probability set of sufficiently short ages: two different agreeing-endpoint outcomes then have different unique maximizing phases above \(1/2\), and the positive extra transition on each side mixes them into every far outcome. The convex reward strictly decreases under that mixing. Continuity follows by dominated convergence in the exponential quantiles.

## Archive draws

- [Lonely Runner first-atom and triple Palm laws](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_lrc_first_atom_conditional_phase_and_triple_palm_20261210.md): keep the measure bias from conditioning on a revealed mark rather than drawing the two endpoints independently. This led to retaining the bridge's terminal mass until after the gain is computed.
- [Cubic flags and a fixed orientation bit](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/riemann_cubic_flag_two_harmonics_one_fixed_orientation_bit_20261211.md): separate a three-phase Fourier magnitude from its rotation. Here the damping \(\mu\) and phase drift \(\omega\) have different effects on a decoder.
- [Discarded totient tail with a skewed threshold](https://github.com/eliottcassidy2000/math/blob/main/research/totient-thin-alias-two-count-skew-switch.md): compare a hard decision in the two limiting regimes separately. In the mask, the \(1/2\) switch responds differently to rare anchors and rare slips.

Midpoint quadrature in the two exponential quantiles with \(1{,}100^2\) points gives \(0.57219373\) and \(0.57648656\) at the two triples above, and the same second value with \(A,B\) reversed. The numerical check is not used for either asymptotic coefficient.
