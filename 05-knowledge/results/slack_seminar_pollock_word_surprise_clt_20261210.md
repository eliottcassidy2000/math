# Pollock word probabilities have exact entropy and Gaussian information fluctuations

December 10, 2026. Extends the [four-state finite-field word model](gauss_pollock_seven_symbol_certified_entropy_20261210.md), [Euler's two-boundary-bit decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1796937426463019), and the [uniform seven-symbol count](pollock_forced_zero_punctures_seven_symbol_20261210/README.md). This concerns the seven-symbol observable at randomly chosen vertical starts, not nonnegative-integer representations.

Write \(a=\log_2 3\), \(H=1+h_2(1/3)\), and \(\sigma^2=a^2/2-2a/3+4/9\). At either twist, for a word W of length k drawn from the uniform Frobenius model, its information content \(-\log_2\Pr(W)\) satisfies
\[
 \frac{-\log_2\Pr(W)-kH}{\sqrt{k}}\ \Longrightarrow\ N(0,\sigma^2).
\]
The same limit holds for the true finite-field sampling law at every eligible sequence of primes p and lengths \(k\to\infty\) with \(k=o(\log p)\), using the true word probabilities at those primes.

## The information in the lifted history

A history specifies k+2 iid fair short-edge bits and the two cubic classes at each site. Conditional on signs, an odd cubic is forced to be a transposition; an even cubic is an identity with probability 1/3 and a three-cycle with probability 2/3. Realize the conditional trials independently on each site and cubic channel, as in the monodromy model. The information in the history is therefore the sum of k+2 plus two scores per site. Each score Z has law
\[
 \Pr(Z=0)=1/2,\quad \Pr(Z=a)=1/6,\quad \Pr(Z=a-1)=1/3.
\]
All \(2k\) scores are pairwise independent: their signs are distinct nonzero binary linear forms in the fair bits (one is a center bit, the other uses its two neighbors), so any two signs are independent; the class trials are independent as well. The vector of the two scores at each site is 2-dependent, since only its two neighboring short bits and its own short bit enter. Its mean is h₂(1/3), and its variance is \(2\operatorname{Var} Z=\sigma^2\). Twisting changes affine signs, not these claims.

For a direct CLT, keep blocks of length \(\lfloor k^{1/4}\rfloor\), separated by two discarded sites. The kept blocks are independent. The discarded centered sum has variance \(O(k^{3/4})\) by pairwise independence and is negligible on scale \(\sqrt{k}\). Each kept centered block is bounded by \(O(k^{1/4})\), so the Lindeberg theorem applies to their total, whose variance is \(k\sigma^2+o(k)\). The extra two boundary bits add only a constant to information.

## Forgetting the history and returning to finite fields

The decoder works at both twists: if two adjacent short bits are fixed, the first cubic sign is known, and the output lists for the two second cubic signs are disjoint. The specific output then determines the class pair and the next bit. Hence each word has at most four lifted histories. When a random history V is sampled, the difference between its information and that of its word W is the posterior score \(-\log_2\Pr(V\mid W)\). Conditional on any W, the probability this exceeds u is at most \(4\cdot2^{-u}\). It is therefore \(O_{\Pr}(1)\) with uniformly bounded fixed moments, which preserves the information CLT. It also gives \(H(W)=kH+O(1)\) and \(\operatorname{Var}(-\log_2\Pr(W))=k\sigma^2+O(\sqrt{k})\).

For the finite-field law, divide the uniform character-count error for each word by p and sum over all strings of length k. The total upper bound is \(O((k+1)p^{-1/2}(\sum_j c_j)^k)\) with the seven fixed error weights c_j from the signed count. The excluded singular starts add \(O(k/p)\). Thus total variation to the model tends to zero when \(k=o(\log p)\). Finally if two laws P,Q have total variation o(1), then for a P-sampled word their likelihood ratio \(P(W)/Q(W)\) tends to 1 in probability: outside any fixed multiplicative neighborhood of 1 the absolute difference of their masses bounds a fixed fraction of P-mass. This includes Q(W)=0 among the exceptional points. Hence using the true finite-field probabilities instead of model probabilities changes normalized information by o(1) in probability, proving the stated transfer.
