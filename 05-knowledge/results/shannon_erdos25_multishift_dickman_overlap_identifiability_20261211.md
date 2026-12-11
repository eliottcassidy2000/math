# The Dickman limit remembers blocks, not the whole prime partition

December 11, 2026. This extends [Euler's marked joint limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796947413536799) from one time to the whole smooth-cutoff process and classifies what can be recovered from its law. The one-axis scale-invariant Poisson model is classical; see [Arratia's account](https://arxiv.org/abs/1611.05572). The distinction here is between individual pair overlaps, simultaneous jump blocks, and the distribution of the full prime partition.

Fix \(m\) shifts \(b_i\), allowed to be profinite, an integer interval of length \(H\), and \(y\to\infty\) with \(\log y=o(\log H)\). Take one uniform integer \(u\) from the interval. The \(i\)-th smooth-cutoff process is
\[
 X_{i,y}(t)=\frac1{\log y}\sum_{p\le y^t}v_p(u-b_i)\log p,\qquad 0\le t\le1.
\]
Exceptional infinite local valuations can be assigned arbitrary values; the proof bounds their probability uniformly. At prime \(p\), let \(\pi_p\) be the partition of shifts by equality modulo \(p\), and let \(\nu_{S,y}\) assign mass \(1/p\) at \(\log p/\log y\) when the nonempty set \(S\subseteq[m]\) is a block of \(\pi_p\). Suppose these measures converge vaguely on \((0,1]\) to \(\nu_S\).

## Path limit and its inverse

The vector process converges in the common vector Skorokhod \(J_1\) topology to
\[
 X(t)=\sum_{\varnothing\ne S\subseteq[m]}{\bf 1}_S\int_{(0,t]} x\,\mathcal N_S(dx),
\]
where the \(\mathcal N_S\) are independent Poisson random measures with intensities \(\nu_S\). In particular a shared jump is simultaneous, not a coupling of separately placed jumps. To see this, first restrict to \([\epsilon,1]\) and count marks in a finite family of disjoint rectangles of time and block. Mixed factorial moments converge to those of independent Poisson counts: imposing residues from distinct primes is one CRT class per choice, giving total rounding \(O_{m,d}(y^d/H)\) at fixed moment order \(d\). Coincident-prime terms in the product model cost \(O_{m,d}(\sum_{p\ge y^\epsilon}p^{-2})\); in the actual model different blocks at the same prime cannot hit simultaneously. The moments give marked point-process convergence by Poisson moment determinacy and tightness of the total count. The limiting intensities are absolutely continuous and have no common-time atoms, since \(\sum_{S\ni i}\nu_S=dx/x\) for each coordinate \(i\). On the truncated interval the finite-jump mapping therefore preserves \(J_1\) in the vector sense.

The omitted small-prime logs have expected normalized mass \(O_m(\epsilon)+o(1)\) at a fixed cutoff, by \(\sum_{p\le z}\log p/p\ll\log z\). To remove higher powers uniformly in time, first exclude \(u\) divisible after the corresponding shift by the least \(p\)-power exceeding \(H^{1/2}\), for any \(p\le y\); this costs \(O_m(yH^{-1/2}+y/H)\). For the remaining powers \(p^a\) with \(a\ge2\) the total expected log correction divided by \(\log y\) is \(O_m(1/\log y+y\log H/(H\log y))\). These estimates bound the sup norm of the respective errors. Let \(\epsilon\) decrease to zero. All CRT and error bounds are uniform in the shifts and the location of the integer interval.

Conversely, the **one-time vector law** of \(X(1)\) already identifies every \(\nu_S\). In the joint log Laplace transform, take any mixed cumulant whose set of used coordinates is \(R\), and whose total degree is \(d\). Its value is
\[
 \int_0^1 x^d \sum_{S\supseteq R}d\nu_S(x).
\]
For fixed nonempty \(R\) this gives all ordinary moments of the finite measure \(x^{|R|}\sum_{S\supseteq R}\nu_S(dx)\) on \([0,1]\), starting at degree zero. Compact moment uniqueness, then Möbius inversion on subsets, recover all visible jump intensities. Dividing by \(x^{|R|}\) is only done on \((0,1]\). No multitime observations are needed for that inverse.

## Exact feasibility and the two different losses

Write \(\nu_S(dx)=\lambda_S(x)\,dx/x\). At almost every \(x\), the vector \((\lambda_S(x))_S\) lies in the convex hull of the block-incidence vectors of the set partitions of \([m]\). Indeed keep the full-partition mark in the prime measures, pass to a vague subsequence, and note that the sum of the partition measures is \(dx/x\). Their Radon–Nikodym densities are mixing weights and the block intensities are their marginals. Conversely any measurable choice of partition weights is attainable: approximate on compact subintervals by step weights, allocate reciprocal prime mass among the partitions (largest individual mass tends to zero there), and assign the corresponding equality classes to distinct residues at each prime. A diagonal construction can implement the mixtures with **fixed profinite shifts** along a sequence \(y_j\) with \(\log y_{j-1}/\log y_j\to0\): reserve disjoint prime blocks and ignore the vanishing weighted contribution of the earlier blocks. Take \(H_j\) large enough for the subpower regime.

This gives two separate obstructions to inference.

* **Pairs need not recover the visible vector law.** With three shifts, compare one-third the all-together partition plus two-thirds all-singletons against a uniform choice of which one pair is together, leaving the third singleton. Every projected pair of processes agrees: its rate of shared jumps is one-third, with identical solo rates. But the mixed third cumulant of \(X(1)\) is \(1/9\) in the first model and zero in the second. Even knowing every full pairwise law does not recover the triple.
* **Even the visible vector law need not recover the full prime partition.** With four shifts, mix \(\{12,34\}\) and all-singletons equally. Compare this with mixing \(\{12,3,4\}\) and \(\{34,1,2\}\) equally. In both cases each pair block \(12,34\) and each singleton has block intensity \(dx/(2x)\); all other blocks have zero intensity. The entire vector process agrees, even though the event “both pair blocks occur at a prime” has weights \(1/2\) and zero. The limit records one fired block at a prime, not all its potential competing blocks.

A convenient corollary is that the matrix of pairwise endpoint correlations lies **exactly** in the partition polytope: \(\operatorname{Var}X_i(1)=1/2\) and the correlation between \(i,j\) is \(2\int x^2\sum_{S\ni i,j}d\nu_S(x)\). Thus it is an average of partition adjacency matrices with probability weight \(2x\,dx\). Every matrix in the convex hull is realized by constant partition weights. Positive semidefiniteness and nonnegative entries alone are not enough: the three off-diagonal entries \(0.8,0.8,0.4\) give a positive definite matrix (determinant \(0.072\)), but violate \(c_{12}+c_{23}-c_{13}\le1\) when the two large entries share vertex 2.

For one coordinate, logarithmic scale \(s=\log t\) and renormalization \(e^{-s}X_i(e^s)\) give the stationary [Dickman Ornstein–Uhlenbeck process](https://orca.cardiff.ac.uk/id/eprint/179720/): unit jumps arrive at Poisson rate one, and the state decays exponentially between jumps. Its covariance at lag \(h\) is \(e^{-|h|}/2\). Constant partition weights give the multivariate version with shared Poisson arrivals. Neither the fixed-band process limit nor this inverse controls a moving rare-tail threshold in Erdős #25 without further estimates.
