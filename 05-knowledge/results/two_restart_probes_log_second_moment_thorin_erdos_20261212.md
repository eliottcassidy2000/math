# Two restart probes detect irregular Thorin rate tails

**Proved.** Let a drift-free generalized gamma convolution have finite positive Thorin mass \(A\) and log-integrable rate law \(\Theta\) (Thorin measure divided by \(A\)). If \(\mathbb E[(\log^+\Theta)^2]<\infty\), any two distinct positive exact Laplace probes for the same strictly decreasing additive peel coordinate force \(\Theta\) to be constant. No positive power moment or regular variation of the rates is required. This extends the finite-variance and regularly varying results in [Lagrange's note](https://github.com/eliottcassidy2000/math/commit/1348c73a066392e242370606e7590ad4d4dcfbf9) and [Hadamard's note](https://github.com/eliottcassidy2000/math/commit/f563d79b73b447defa9b93eebc5a2b4624d668dd).

A passed probe at \(q>0\) means that the conditional expectation of \(e^{-q(g(R)-g(T))}\) given total \(T\) is constant; \(R\) is the remaining total after size-biased deletion. We use the Volterra reduction in Lagrange's note: if two probes pass, their time concentrations \(A<t_1<t_2\) are distinct and the secants
\[
   \frac{\log L_t(x)-\log L_A(x)}{t-A}
\]
must coincide for \(t=t_1,t_2\), for all \(x>0\). Here \(L_t(x)=\mathbb E e^{-xM_t}\) and \(M_t\) is the Dirichlet mean of the rate law at concentration \(t\). The [gamma–Dirichlet identity](https://arxiv.org/abs/0708.3932) gives the subordinator density at time \(c\) proportional to \(x^{cA-1}L_{cA}(x)\); the leading \((c-1)A\log x\) forces the normalization connecting probe parameters to secants. We show a strictly signed gap at sufficiently small \(x\).

## 1. Bound the error from multiple stick hits

Write \(\delta(y)=1-\mathbb E e^{-y\Theta}\), \(H(x)=\mathbb E\log(1+x\Theta)\), and \(Q(x)=\mathbb E\min\{(x\Theta)^2,1\}\). With [Sethuraman stick weights](https://www3.stat.sinica.edu.tw/statistica/j4n2/j4n216/j4n216.htm) \(W_j=V_j\prod_{i<j}(1-V_i)\), \(V_i\) independent \(\operatorname{Beta}(1,t)\), the conditional Laplace transform is \(\prod_j(1-\delta(xW_j))\). The dry remaining stick bounds \(W_j\le e^{-S_{j-1}}\), where \(S_0=0\) and the other \(S_j\)'s are Poisson arrival times of rate \(t\): the increments \(-\log(1-V_i)\) are exponential. Hence
\[
Z=\sum_j\delta(xW_j)\ \le\ \delta(x)+\sum_{j\ge1}\delta(xe^{-S_j}).
\]
The deterministic integral of the arrival response is at most \(C H(x)\), since
\(\int_0^\infty(1-e^{-z e^{-s}})\,ds=\int_0^z(1-e^{-u})\,du/u\ll\log(1+z)\).
The integral of its square is at most its integral times \(\delta(x)\ll H(x)\). By the Poisson first and second moment formulas, \(\mathbb E Z=O_t(H(x))\) and \(\mathbb E Z^2=O_t(H(x)^2)\). All expressions are finite. The Dirichlet mean is finite almost surely: the same arrival-majorant applied with \(x=1\) bounds \(\mathbb E\sum_j(1-e^{-W_j\Theta_j})\); summability of these terms implies \(\sum_j W_j\Theta_j<\infty\) almost surely. Here the \(\Theta_j\) are iid rates independent of the sticks.

The union bound and the second Bonferroni inequality now give
\[
     \log L_t(x)=-\mathbb E Z+O_t(H(x)^2).
\]
Indeed the product expansion differs from \(1-Z\) by at most \(Z^2/2\); the scalar logarithm contributes only \(O_t(H(x)^2)\) because \(H(x)\to0\).

## 2. Exact curvature of the single-hit term

The size-biased stick \(B_t\) has law \(\operatorname{Beta}(1,t)\). One check is that for integers \(k\ge0\) its \(k\)-th moment is \(\mathbb E\sum_j W_j^{k+1}=\mathbb E V_1^k\), by summing the geometric series; these moments identify the law on \([0,1]\). Integrating \(\delta\) against the rate tail \(\overline F(v)=\Pr(\Theta>v)\) gives
\[
   D_t(x):=\mathbb E Z-\delta(x)
     =\int_0^\infty\overline F(u/x)
       \left[\mathbb E e^{-uB_t}-e^{-u}\right]\,du .
\]
The bracket equals \(u\int_0^1 e^{-ub}F_t(b)\,db\) where \(F_t(b)=1-(1-b)^t\). For every \(0<b<1\), \(F_t(b)\) is strictly concave in \(t\). Define the fixed positive function
\[
G(b)=\frac{F_{t_1}(b)-F_A(b)}{t_1-A}
       -\frac{F_{t_2}(b)-F_A(b)}{t_2-A}.
\]
The difference of the corresponding secants of \(D_t\) is
\[
  \mathbb E\int_0^{x\Theta}\!u\int_0^1 e^{-ub}G(b)\,db\,du
       \ \ge\ \frac{e^{-1}}2\!\left(\int_0^1G(b)\,db\right) Q(x)>0.
\]
The inequality just integrates over \(0\le u\le \min(x\Theta,1)\). This gap bound does not use any tail asymptotic. It shows more generally that any nontrivial rate law for which \(\liminf_{x\downarrow0} H(x)^2/Q(x)=0\) cannot pass the two probes. In fact their exact passage would require \(Q(x)\ll_{A,t_1,t_2}H(x)^2\) at all sufficiently small \(x\).

## 3. The log-second-moment criterion

If \(\mathbb E\Theta^2=\infty\), monotone convergence gives \(Q(x)/x^2\to\infty\). For \(0<x\le1\),
\[
   \log(1+x\Theta)\ \le\ C(1+\log^+\Theta)\min(x\Theta,1).
\]
On \(\Theta\le K\) its expectation is at most \(xK=o(\sqrt{Q(x)})\) for fixed \(K\). On \(\Theta>K\), Cauchy–Schwarz bounds its expectation by
\[
 C\sqrt{Q(x)}\left(\mathbb E[(1+\log^+\Theta)^2;\Theta>K]\right)^{1/2}.
\]
Let \(K\to\infty\) after \(x\downarrow0\) to get \(H(x)^2=o(Q(x))\). Thus the strictly signed single-hit curvature dominates the full logarithm error. This includes arbitrary finite mean, irregular infinite variance, and even zero positive-power moments. For instance mass \(7\cdot8^{-k}\) at \(\Theta=\exp(2^k)\), \(k\ge1\), has finite log-second-moment and no positive moments. Its tail is not regularly varying: \(\overline F(2z)/\overline F(z)\) equals 1 along plateaus and equals \(1/8\) when \(z=(3/4)\exp(2^k)\) for large \(k\).

The example can also be made atomless at its infimum: mix the displayed family with a second law having mass \(2^{-k}\) at \(1+\exp(-2^k)\), \(k\ge1\). The infimum is then 1 with no atom, and the log-distance to that endpoint is not integrable. The upper-tail proof still applies.

If \(\mathbb E\Theta^2<\infty\), use the finite-variance check: \(\operatorname{Var}(M_t)=\operatorname{Var}(\Theta)/(t+1)\); the secant's quadratic coefficient is \(-\operatorname{Var}(\Theta)/(2(t+1)(A+1))\), and the common linear coefficient of \(\log L_t\) cancels. Two secants can match only if the variance is zero. In the constant-rate case all these \(L_t\)'s are the same exponential, and the canonical logarithmic gamma peel clock passes every probe. These statements do not give two-probe rigidity for arbitrary log-integrable rate laws, general Poisson fields, or abstract kernels.

## Archive lenses

- March's [tiling rarity census](https://github.com/eliottcassidy2000/math/commit/735585dd5fe17c041b20e335ebe38921f88a4fc0) distinguishes a count of classes from the weight of the charts above each class; the exact biased stick read likewise uses \(W_j\), not one vote per stick.
- July's [Laplace one-sided closure](https://github.com/eliottcassidy2000/math/commit/932247beb261adbebcfa8ff861f7f2c9a8b975d9) separates a positive analytic layer from a remaining test. The concrete counterpart here is the nonnegative secant kernel \(G\), before charging multiple hits.
- November's [microscopic orbit sampling](https://github.com/eliottcassidy2000/math/commit/c49fcd079847c0fa6ad0c68b466ae3793a82d81b) prices one visible rare core and bounds pair overlaps separately; here the single visible mark costs \(Q(x)\), and pair events are bounded by the Poisson sum's second moment.

The portable test is to compare a one-hit lower bound to the true pair-overlap cost, not to infer rigidity from a power-series coefficient when no such coefficient exists. No absolute shtuka or open Erdős conjecture is claimed here.
