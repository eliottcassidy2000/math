# The integer totient-tail crossover at several nearby cutoffs

A prime-tail threshold at an integer has two landing mechanisms. Moving the cutoff by \(y/(\log y)^{1/k}\) leaves the bulk mechanism untouched to leading order, but it can remove a specified fraction of the near-endpoint \(k\)-prime mechanism. This is a joint refinement of [Euler's single-cut crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1797039209973949), not a solution of [the derivative question in Erdős #50](https://conjectures.io/problems/erdos50-erdos-50).

Let independent \(X_p\) equal 1 with probability \(1/p\), and put \(T_u=\sum_{p>u}X_p\log(p/(p-1))\). Fix \(k\ge1\), write \(L=\log y\) and \(\epsilon=L^{-1/k}\), and take finitely many fixed shifts \(0=s_0\le s_1\le\cdots\le s_r\) and real parameters \(\lambda_i\). Set \(u_i=y(1+s_i\epsilon)\) and
\[
 {\cal A}_i=\{u_i T_{u_i}>k-\lambda_i(\log u_i)^{-1/k}\}.
\]
Then
\[
 L^{k+1}\Pr\!\left(\bigcap_{i=0}^r{\cal A}_i\right)
 \longrightarrow
 I_k+\frac{(\min_i(\lambda_i+ks_i)-ks_r)_+^k}{(k!)^2},
 \qquad
 I_k=\frac1{(k+1)!}\int_{\substack{0<x_j<1\\\sum x_j>k}}\prod_{j=1}^{k+1}\frac{dx_j}{x_j}.
\]
The cutoffs all see the *same* independent prime choices. In particular, with one displacement \(s\) and common parameter \(\lambda>0\), the conditional survival probability tends to
\[
 \frac{I_k+(\lambda-ks)_+^k/(k!)^2}{I_k+\lambda^k/(k!)^2}.
\]
The event difference in either direction has limiting scaled probability \(\{\lambda_+^k-(\lambda-ks)_+^k\}/(k!)^2\) for any real \(\lambda\). The two statements about losses follow from the joint expression and the two equal marginal limits. For \(k=1\) the bulk constant is \(I_1=\pi^2/12\).

## Truncation and prime inputs

Keep only jumps \(x_p=y\log(p/(p-1))\) above \(\beta=L^{-B}\), with fixed \(B>k+2\). The total mean of the remaining scaled tail is \(O(L^{-B-1})\), by dyadic summation of the prime bound. Markov at \(\eta\epsilon\), for any fixed \(\eta>0\), makes the failure probability \(o(L^{-k-1})\), simultaneously at all specified cutoffs since their omitted sums are bounded by a common tail times \(1+O(\epsilon)\). The retained set of potential primes is finite and its expected number of selections is \(O(\log L/L)\), by Mertens or partial summation. The probability of \(k+2\) or more selections is \(o(L^{-k-1})\), by the \((k+2)\)-nd binomial moment. Fewer than \(k\) selections cannot cross the first threshold outside the negligible discarded-tail event.

We use the classical prime number theorem with exponentially small-in-a-power-of-log relative error; [the unconditional remainder is recorded here](https://dlmf.nist.gov/27.12#E1). It implies all interval estimates needed here, both on compact scaled bands and in \(y/L^A\) windows with any fixed \(A\). Explicitly, on compact \(x\)-bands bounded away from zero, the weighted prime process \(L\sum_{p>y}p^{-1}\delta_{x_p}\) converges to \(dx/x\) on \((0,1)\). In the near-one coordinates \(d_p=(1-x_p)/\epsilon\), the weighted measure \((L/\epsilon)\sum_{p>y}p^{-1}\delta_{d_p}\) converges on fixed bounded sets to Lebesgue measure on \([0,\infty)\). The latter is partial summation over intervals of length comparable to \(y\epsilon\). Both measures have vanishing maximum atomic weight, so diagonals do not affect finite product integrals. In the retained band the probability of no additional selections is \(1-o(1)\), uniformly over a fixed marked tuple.

## The two contributions

**Exactly \(k\) jumps.** The total at the first threshold forces all \(d_p\) into a fixed compact interval (up to the discarded-tail buffer). If a jump is removed by the last cutoff, the remaining \(k-1\) cannot cross it. All must therefore have \(d_p>s_r+o(1)\), since \(p>y(1+s_r\epsilon)\) is equivalent to that condition to first order on this scale. For survivors, \(u_i\log(p/(p-1))=1-\epsilon(d_p-s_i)+O(\epsilon^2)\) uniformly on this compact set. The conditions become \(\sum d_p<\min_i(\lambda_i+ks_i)\), up to errors bounded by \(O(\eta)+o(1)\). The prime intensity product on these coordinates contributes \((\epsilon/L)^k=L^{-k-1}\), and the simplex above the lower bound \(s_r\) has volume \((\min_i(\lambda_i+ks_i)-ks_r)_+^k/k!\). Divide by \(k!\) for unordered primes and let the buffer shrink.

**Exactly \(k+1\) jumps.** Away from all boundary faces, the event becomes \(\sum x_j>k\), all selected primes survive the later cutoffs, and every scaling differs from the first by \(1+O(\epsilon)\). This gives the bulk integral after dividing by \((k+1)!\). To control the omitted face near zero, put the smallest \(x\)-coordinate into a dyadic band of size \(t\), with \(\beta\le t\le\gamma\). A qualifying tuple then has each of the other \(k\) coordinates within \(O(t+\epsilon)\) of 1. PNT or partial summation bounds the smallest-prime weighted intensity by \(O(1/L)\) per band; the other \(k\) intensities are each \(O((t+\epsilon)/L)\), uniformly because the windows have width at least the polylogarithmic scale \(y\epsilon\). After multiplying by \(L^{k+1}\), the sum over the dyadic bands is \(O(\gamma^k+\epsilon^k\log(1/\beta))=O(\gamma^k)+o(1)\). The face near 1 and the hypersurface \(\sum x_j=k\) on compact bands have measure tending to zero as their neighborhoods shrink. This proves the same integral at every joint cutoff, and proves finiteness of \(I_k\). The buffer errors vanish by the same simplex and compact-band estimates.

The two landing mechanisms consequently coexist at the marginal threshold, but only one loses mass when the cutoff moves on the microscopic crossover scale.
