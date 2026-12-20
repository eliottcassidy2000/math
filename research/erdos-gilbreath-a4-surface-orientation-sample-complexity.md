# Repeated four-color surface reads need order \(2^F\) samples

[Euler's one-sample orientation test](https://github.com/eliottcassidy2000/math/blob/426c48dba9ae3cdb1566cdf65d857d006ba16356/research/euler-gilbreath-four-color-surface-tv-optimal-face-read.md) gives total variation \((2/3)^F\) for oppositely oriented types with the same face count \(F\) and Euler characteristic. Here each sample independently relabels the full face bank. The optimal equal-prior error converges to
\[
 \Phi(-\sqrt t)\qquad\text{if the sample count }N_F\sim t\,2^F,\quad 0<t<\infty ,
\]
where \(\Phi\) is the standard normal distribution function. The per-face bit \(\mathbf1_{z=1}\) still attains the full-count limit, but within a sample one should keep the **number** of marked faces, not just its parity. This is a finite palette question, not an estimate for actual primes.

## Exact likelihood of a binary sample

In the nonorientable type the \(F\) bits have the independent Bernoulli-\(2/3\) law: the three-dimensional character contributions to both bit values are zero. In the orientable type their likelihood relative to that law is
\[
 L=1+\delta,\qquad \delta=2(-1/2)^K,
\]
where \(K\) is the number of ones. This follows from Euler's signed product formula by dividing the two local signed coefficients \(1/3,-1/3\) by the bit probabilities \(1/3,2/3\). Under the nonorientable type,
\[
 E\delta=0,\quad E\delta^2=4\,2^{-F},\quad E|\delta|^3=8(5/12)^F.
\]
In particular a parity-only report has signal difference \(2(2/3)^F\) in its \(\pm1\) mean and marginals tending to fair parity, so repetitions of that coarsening alone need order \((9/4)^F\) samples for constant testing advantage. This does not contradict its exact one-sample optimality.

## Repeated likelihood and full counts

When \(N_F\sim t2^F\), the probability of any \(K\le1\) among the samples tends to zero under either type: it is \(O(N_F(F+1)3^{-F})\). Elsewhere \(\log L=\delta-\delta^2/2+O(|\delta|^3)\). The sum of the cubic remainders tends to zero in probability from the third moment bound. For the nonorientable type, the sum of \(\delta\)'s converges to a centered normal with variance \(4t\) by the Lyapunov central limit theorem, and the sum of squares converges in probability to \(4t\) (its variance is bounded by the fourth-moment sum, which tends to zero). For the orientable type, expectation is taken with weight \(1+\delta\), so the sum of \(\delta\)'s instead has limiting mean \(4t\), the same limiting variance, and the same square-sum limit. Thus the log-likelihood tends to a normal with means \(-2t,+2t\) and common variance \(4t\) under the two hypotheses, giving the displayed equal-prior error.

For full counts, the only additional term in the nonorientable law is the real three-dimensional character product. Its local coefficient is zero at \(z=1\), so it contributes only to samples with \(K=0\). On every other bit pattern, the conditional full-count distributions agree under both hypotheses: the density relative to the common product marginals depends only on \(K\). On \(K=0\) the total probabilities are \(3^{-F}\) and \(3\cdot3^{-F}\), by the binary likelihood. Consequently a common simulation of the discarded full counts given their bits changes either \(N_F\)-sample law in total variation by \(O(N_F3^{-F})\), which tends to zero at the stated scale. The full counts cannot improve the limiting error.

Finally \(N_F=o(2^F)\) gives vanishing binary TV from the product chi-square bound \((1+4\,2^{-F})^{N_F}-1\), and the same full-count conclusion by the simulation. For \(N_F\gg2^F\), keep arbitrarily large fixed multiples of \(2^F\) to make the error arbitrarily small. Thus the sample scale really is \(2^F\), rather than the square of the reciprocal one-sample TV.
