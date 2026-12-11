# The physical carry-tour profile survives arbitrary bias, on its own clock

December 11, 2026. Consider the carry clocks \(Q_n=A^n-B^n\) from the [literal fork](kaczynski_collatz_shortest_cyclic_carry_code_decoder_20261211.md), where \(A>B\), \((A,B)=1\). It is enough that \(A\ge10,\ B\ge4,\ r=B/A\le1/10\). Independently take each long block with probability \(\beta_n\in(0,1)\), possibly tending to either deterministic end. Define the unit-carry decay of a single tour by
\[
 \gamma_\beta=\sum_{d\ge0}-\log\left|1-\beta+\beta e^{2\pi i r^d/A}\right|.
\]
If the integer number of tours \(t_n\) satisfies \(n e^{-2t_n\gamma_{\beta_n}}\to\lambda\in(0,\infty)\), then
\[
       \|\mathrm{Law}(\text{endpoint})-\mathrm{Unif}(\mathbb Z/Q_n)\|_{\mathrm{TV}}
       \ \longrightarrow\ 2\Phi(\sqrt{\lambda/2})-1.
\]
The endpoint is in the normalized good clock. A deterministic affine translation of its all-short anchor leaves TV unchanged. This extends the [fair profile](https://app.slack.com/archives/C0CR5PHT4LR/p1796958297538999), not the independent digit alphabet or the support threshold; full support is bias-independent for every positive bias short of one.

## 1. Charge the number of nonzero carries, even for very small bias

Let \(\alpha=4\beta(1-\beta)\) and \(f_\beta(x)=-\frac12\log(1-\alpha\sin^2\pi x)\). Centered phases satisfy \(k_i=A\theta_i-B\theta_{i+1}\in\mathbb Z\) cyclically. Write \(y_i=\min(|\theta_i|,1/4)\). On \([-1/2,1/2]\), the sine chord and monotonicity give \(f_\beta(\theta_i)\ge4\alpha y_i^2\). Also
\[
                  1_{k_i\ne0}\le A y_i+B y_{i+1}.
\]
If both phases are unclipped this follows from the integer carry, and if a phase is clipped its coefficient is already at least four. Therefore any cluster of \(s\) nonzero carries costs at least \(Js\) on its own sites and their successors, where \(J=4\alpha/(A+B)^2\). No assumption that the isolated approximate phases stay small is needed in this multi-site bound.

For the actual unit pulse, use \(-\log(1-u)\le u/(1-u)\) and \(\sin^2\pi/A\le1/10\). It gives
\[
 \gamma_\beta\le\frac{\alpha\pi^2}{2A^2(1-r^2)(9/10)},
 \qquad J/\gamma_\beta>0.58>1/2,
\]
uniformly in \(\beta\); also \(\gamma_\beta\asymp_{A,B}\alpha\). A well-separated singleton of absolute carry at least two has central phase of absolute size at least \((2-o(1))/A\), so even the coarse sine bound \(f_\beta(x)\ge2\alpha x^2\) charges \((8-o(1))\alpha/A^2>\gamma_\beta\). A singleton of magnitude one costs at least \(\gamma_\beta-O(\alpha n^{-3})\) on its preceding half-gap when the separation threshold is a sufficiently large fixed multiple of \(\log n\). This follows by truncating the geometric pulse; the phase error from the other clusters is a geometric tail, and \(f_\beta'\) is bounded by \(O(\alpha)\) on that small-phase interval.

All these charges can be assigned to disjoint regions between clusters. For \(s\ge2\) a cluster has at most \(n(C\log n)^{s-1}(A+B+1)^s\) possible placements and carry values. At the stated time its squared Fourier weight per placement is at most \(n^{-(J/\gamma_{\beta_n})s+o(s)}\), and the sum over such clusters tends to zero. If the cyclic gaps never separate, \(s\gg n/\log n\) and the same global energy bound with \(\binom ns(A+B+1)^s\) counts all such cases. Non-unit singleton clusters vanish by their strict one-site bound. The good singleton square energies have a bounded factorial collection tail, using \(n^m/m!\) for their unordered positions. Thus only separated signed unit pulses contribute to the limiting Fourier norm.

## 2. The moving complex phase does not change the Wick law

On a fixed small-phase interval the complex function \(g_\beta(x)=\log(1-\beta+\beta e^{2\pi i x})\) has \(|g_\beta''(x)|\ll\alpha\), uniformly in bias, by differentiation. For a fixed number of well-separated unit pulses, the signed phases are the sum of their geometric profiles; the interactions in the log multiplier are at most \(O_m(\alpha n r^{R})\) with a suitable separation \(R\asymp\log n\). After multiplying by \(t_n\) this is still negligible, since \(t_n\alpha=O(\log n)\). The finite periodic pulse itself differs in log-modulus from the infinite one by \(O(\alpha n r^n)\). Thus the complex multipliers factor into the corresponding single-pulse multipliers, with relative error \(o(1)\), not just equality of their absolute values.

Under a uniform endpoint, apply the [fair case's carry relation argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796958297538999) to the same characters; it depends on the carries, not their probabilities. For clarity, in a fixed moment of pulse characters, zero total frequency means the summed carry vector is \((AI-BP)z\) for an integer vector \(z\) and cyclic shift \(P\). Its entries are bounded in terms of the moment order, since \(\|z\|_\infty\le\|k\|_\infty/(A-B)\). A sufficiently long zero-carry gap forces \(z\) to be zero throughout that gap, by iterating \(Az_i=Bz_{i+1}\) and using coprimality and the bound. Hence each separated cluster can satisfy the lattice relation only on its own. A cluster with one or two signed pulse factors has \(\|k\|_\infty\le2<A-B\), so it is possible only when those factors are opposite at the same site. At maximal free-site count only these pairs survive, and the complex phase of a single-pulse coefficient cancels against that of its conjugate. This gives a score Gaussian of variance two before the usual normalization and the corresponding Wick polynomials for the separated multi-pulse sums. The joint approximation follows by comparing squared and mixed moments with those polynomials, using the same no-internal-pair rule as in the fair case.

The limiting likelihood under uniform is therefore \(\exp(\sqrt{2\lambda}\,Z-\lambda)\) for \(Z\) standard normal. The factorial Fourier tail just proved gives uniform integrability, yielding the asserted TV profile. The argument uses the complete-tour time and any sequence of biases with the prescribed clock, not an interchange of a fixed-bias limit with \(\beta\to0\).

In particular, bias cannot speed the physical clock: \(\gamma_\beta\) is maximized at \(\beta=1/2\). When \(\beta\to0\), \(\gamma_\beta\sim 2\beta\sum_{d\ge0}\sin^2(\pi r^d/A)\); the rescaled profile remains the same even though the binary word length needed for mixing diverges on the slower clock.
