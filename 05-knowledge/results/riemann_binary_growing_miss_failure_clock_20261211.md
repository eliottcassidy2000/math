# Failure clocks with a positive, possibly growing miss budget

Use the [binary positive-radius model](https://github.com/eliottcassidy2000/math/commit/8a60e2ed415abb256fd14b432783429527e7ce27). Draw marks independently. A nonzero linear reader is alive until its \((r+1)\)-st zero output, for an integer \(r\ge1\) that may depend on \(n\). Center at \(K\) retained marks with
\[
 2^n\Pr(\mathrm{Bin}(K,1/2)\le r)\longrightarrow\lambda\in(0,\infty).
\]
Keep the same \(r\) when following the stream before and after the center. The conclusion holds for uniform marks, or uniformly Fourier-biased marks with \(K\epsilon_n=o(1)\), where \(\epsilon_n\) bounds every nontrivial additive character mean.

* If \(r/K\to u<1/2\), the residual failure process lives on the integer mark clock. Write \(\rho=u/(1-u)\) and \(p=(1+\rho)/2=1/[2(1-u)]\). The failure addresses have independent Poisson occupancies of means \(\lambda(1-p)p^j\), \(j\in\mathbb Z\), taking \(j\) to be the last live offset from \(K\). Thus the [geometric gap and phase-dependent tie law](https://github.com/eliottcassidy2000/math/commit/c2f4aebfc031e3729e0f615e95c05ea76450d5cf) applies with this \(p\). In particular all sublinear positive miss budgets use \(p=1/2\), even if the budget itself goes to infinity.
* If \(r/K\to1/2\), set \(b=1-r/(K-r+1)\). On the clock \(x=(b/2)j\), the failure process converges to the Poisson point process of intensity \(\lambda e^{-x}\,dx\). The final gap has the mean-one exponential law, and the chance of a tie tends to zero.

## The remaining miss budget is itself a clock

Given a single reader alive at \(K\), let \(R=r-\mathrm{Bin}(K,1/2)\) conditioned to be nonnegative. The relative mass at \(R=j\) versus \(R=0\) is
\[
 \frac{\binom K{r-j}}{\binom K r}
 =\prod_{i=0}^{j-1}\frac{r-i}{K-r+i+1}.
\]
If \(u<1/2\), these ratios converge to \(\rho^j\), interpreting the sparse case as residual zero, and are uniformly dominated by a convergent geometric envelope. So \(\Pr(R\ge j)\to\rho^j\). The future one-reader death event by time \(t\) is having more than \(R\) misses. Mixing with the future binomial count \(B_t\) gives survival \(\mathbb E\rho^{B_t}=p^t\). Thus although each fixed residual value would give a negative-binomial clock, the observed survivor population has a geometric clock.

Near half capacity the threshold implies \(K b^2\to\infty\), since \((K/2-r)/\sqrt K\to\infty\). For bounded \(bj\), the displayed ratios are \((1-b)^j(1+o(1))\) uniformly (the logarithmic cumulative error is \(O(j^2/K)\)). They are globally bounded by \((1-b)^j\), so normalization and a Riemann sum give \(bR\Rightarrow\mathrm{Exp}(1)\). At \(t=\lfloor2x/b\rfloor\) future steps, \(b B_t\to x\) in probability by the binomial variance bound. Hence survival at that offset tends to \(e^{-x}\).

The same argument applies from any bounded earlier offset, using the rescaled clock in the near-half regime. In that case changing \(K\) by \(O(1/b)\) preserves \(b\) up to relative \(o(1)\), from \(K b^2\to\infty\). Divide the survival probability at the center by the survival ratio from the earlier offset to obtain the earlier expected count, \(\lambda p^{-L}\) at integer offset \(-L\) or \(\lambda e^L\) at rescaled offset \(-L\).

## Joint point process

Start at any such earlier offset and mark each successful reader by the interval of its future death. For any prescribed bounded tuple of linearly independent readers, the initial and future bit streams are independent per reader; the calculations above give their class probabilities. The sum of contributions from dependent tuples to every fixed mixed factorial moment is at most their contribution at the initial count and is \(o(1)\) by the positive-radius result. For biased marks the bounded-rank table likelihood ratio stays \(1+o(1)\), since the initial and future observations together number \(O(K)\). Therefore counts in disjoint classes are asymptotically independent Poisson with the given means. Start farther to the left for any fixed set of test bins. The last two deaths are tight by the Poisson count at sufficiently early offsets and the first moment at sufficiently late offsets. Diffuseness in the near-half limit rules out ties and gives the usual exponential final gap by the change of variable \(y=\lambda e^{-x}\), which sends the address process to a homogeneous Poisson process on \((0,\infty)\).

Positive errors change the exact binary consistency obstruction into independent survival after conditioning on the *right remaining budget*. This calculation does not assume independence of general arithmetic marks.
