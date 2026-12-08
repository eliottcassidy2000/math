# Erdős #50: a prime-gap series test and a pointwise spike certificate

This is a second route after the [high-radical result](HIGH-RADICAL.md). The latter conditions on the possibility of a flat positive tangent. Here we instead follow the prime addresses themselves, obtain a sharp series test for very large gaps, and turn a large gap into a one-sided obstruction to such a tangent.

Write \(Y=\sum_p a_pB_p\), \(a_p=-\log(1-1/p)\), with independent \(B_p\) of mean \(1/p\). Its law is the logarithmic image of the classical totient-ratio law. Denote the selected primes by \(p_1<p_2<\cdots\), put \(D_n=\prod_{i\le n}p_i\), and set \(h_n=Y-\sum_{i\le n}a_{p_i}\). There are almost surely infinitely many selected primes. For background on the law see [Tenenbaum and Toulmonde](https://projecteuclid.org/journals/functiones-et-approximatio-commentarii-mathematici/volume-35/issue-none/Sur-le-comportement-local-de-la-r%C3%A8partitionde-lindicatrice-dEuler/10.7169/facm/1229442631.pdf); for an analogous Liouville phenomenon in the **shifted-prime** totient law see [Sehrawat, v18](https://arxiv.org/abs/2603.11196v18).

## An exact series boundary in the address index

For each fixed positive nondecreasing sequence \(F(n)\ge1\),
\[
 \log p_{n+1}>F(n)\log D_n \quad\text{infinitely often a.s.}
 \quad\Longleftrightarrow\quad \sum_{n\ge1}1/F(n)=\infty.
\]
The same iff holds for \(\log(1/h_n)>F(n)\log D_n\). The test is for thresholds fixed in advance; it does not assert a pathwise simultaneous equivalence for arbitrary thresholds fitted to the address afterwards.

**Proof.** Lay out consecutive intervals indexed by primes, each of length \(a_p\), on the nonnegative real line. On this line run a rate-one Poisson process. The event that the \(p\)-interval is occupied has probability \(1-e^{-a_p}=1/p\), independently across primes. The chance of two or more arrivals in the interval is \(O(a_p^2)\), summable; consequently only finitely many intervals have multiple arrivals. After a finite random index shift \(J\), the \(n\)-th occupied interval contains the \((n+J)\)-th Poisson arrival \(\Gamma_{n+J}\). By Mertens' product and the shrinking interval lengths,
\[
  \log\log p_n=\Gamma_{n+J}-\gamma+o(1).
\]
Thus \(p_n\) has order on the log-log scale given by the strong law, \(\log\log p_n\sim n\). The normalized earlier sum satisfies, eventually,
\[
 1\le \frac{\log D_n}{\log p_n}
 \le 3 W_{n+J},\qquad
 W_m=1+\sum_{r\ge1}\exp[-(E_m+\cdots+E_{m-r+1})],
\]
where the arrival spacings \(E_m\) are exponential of mean one, extended independently to negative indices. Indeed for all sufficiently late \(i\le n\) the ratio \(\log p_i/\log p_n\) is at most twice the exponential of the negative corresponding spacing sum; the finitely many early \(i\) contribute \(o(1)\). The stationary \(W_m\) is a function of i.i.d. spacings under the shift, hence ergodic, with expectation \(\sum_{r\ge0}2^{-r}=2\). Indices with \(W_m\le4\) have positive asymptotic density almost surely.

To avoid treating the random shift \(J\) as predictable, prove the next tests simultaneously for all fixed integer shifts \(j\), then apply them with \(j=J\) on each sample path. For convergence, \(\log p_{n+1}/\log p_n\le2 e^{E_{n+J+1}}\) eventually. The probability that \(e^{E_{m+1}}>F(m-j)/2\) is at most \(2/F(m-j)\); ordinary Borel–Cantelli suffices. For divergence, on \(W_m\le4\) the denominator \(\log D_n/\log p_n\) is at most 12, with \(m=n+J\), and the next prime log ratio is at least \(e^{E_{m+1}}/2\). For each fixed \(j\), the event \(W_m\le4,\ e^{E_{m+1}}>24F(m-j)\) has conditional probability \({\bf1}_{W_m\le4}/(24F(m-j))\) given the past. Its sum diverges almost surely: a positive asymptotic density subseries of a divergent series of nonincreasing positive terms diverges, by partial summation. Conditional Borel–Cantelli gives infinitely many successes.

For any fixed \(\epsilon>0\), almost surely the full tail beyond every sufficiently large real \(u\) is \(O(u^{-1+\epsilon})\). Indeed its expectation is \(O(1/u)\) by comparison to the sum over all integers, then Markov on dyadic \(u\) and monotonicity suffice. Since \(h_n\ge a_{p_{n+1}}\ge1/p_{n+1}\), applying the tail estimate at \(p_{n+1}/2\) shows \(\log(1/h_n)\sim\log p_{n+1}\) almost surely. Replacing \(F\) by constants times \(F\) leaves the series test unchanged and transfers the result.

In particular \(F(n)=n\log n\log\log n\) succeeds infinitely often; \(F(n)=n\log n(\log\log n)^{1+\eta}\) eventually fails for every fixed \(\eta>0\). As \(\log\log D_n\sim n\) (bound \(D_n\) between \(p_n\) and \(p_n^n\)), this yields quantitatively very strong Euler-product approximants, not just arbitrary rational approximants. The totient-ratio law gives full mass to Liouville values: finite ratios have rational reduced denominators at most \(D_n\), and \(|e^{-Y}-\varphi(D_n)/D_n|\le h_n\). The law is continuous, so the sampled value is irrational almost surely and the reduced denominators tend to infinity along these approximations.

## Deterministic one-sided obstruction, including a family version

Write \(t_D=-\log(\varphi(D)/D)\) for a squarefree finite address. If \(t_D=t-d\) with \(d>0\) small and every selected prime at most \(1/d\), then
\[
 \mu([t-d,t-d/2])\gg\frac1{\varphi(D)\log(1/d)}.
\]
To see it, fix all bits through \(C/d\) to that exact finite address. Its probability is the Mertens product through \(C/d\), divided by \(\varphi(D)\). The independent tail after \(C/d\) has mean \(O(d/C)\); choosing a large fixed \(C\) gives probability at least one half of a tail at most \(d/2\). There is no cancellation between these disjoint prime-cylinder events. In particular at any \(t\) of finite left upper slope, **every sequence of finite marks from below** must satisfy \(\liminf_{t_D\uparrow t}\varphi(D)(t-t_D)\log(1/(t-t_D))>0\), whenever there is such a sequence. If a subsequence had product tending to zero, \(\varphi(D)/D\to e^{-t}>0\) would force \(dD\to0\) and automatically place all selected primes below \(1/d\); the displayed bound would contradict the slope bound. A common-window version sums the weights \(1/\varphi(D)\): for marks in \([t-2h,t-h]\) with primes at most \(1/h\), fix heads through \(C/h\); they are disjoint and all contribute with probability at least a half into \([t-2h,t-h/2]\). Finite left upper slope therefore forces the sum of those weights to be \(O(h\log(1/h))\). The gap test gives explicit cylinders witnessing infinite left upper slope in almost every address, and the direction reverses on the original totient-ratio axis.

This detects spikes but does not establish that every prospective exceptional real centre admits these approximants. The known singularity of the law already rules out positive derivative almost everywhere for Lebesgue measure; the address test supplies a different, explicit arithmetic obstruction, not the missing all-centre assertion of #50.
