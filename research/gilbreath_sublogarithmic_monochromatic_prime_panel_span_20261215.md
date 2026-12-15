# Sublogarithmic span for growing-modulus Gilbreath zero panels

This keeps a parameter that is usually discarded in applying [Maynard, Dense clusters of primes in subsets, proof of Theorem 3.3](https://compositio.nl/Content/prize2018_maynard.pdf#page=12): the prefactor of the log-length interval in which the consecutive primes are found. Compare the existing [two-sided marker bundles](https://github.com/eliottcassidy2000/math/blob/ae0d58b49f207751effc3997adcf3026ff04e11c/research/gilbreath_simultaneous_two_sided_marker_bundles_20261214.md), which use monochromatic cores and separately find their exits. The new assertion concerns the **physical span of the core itself**, not where a separating exit occurs.

## Actual-prime statement

Fix 0<λ<1. Uniformly over even Q with 4≤Q≤(log X)^λ and over each reduced class a mod Q, for every sufficiently large X there are X^(1−o(1)) pairwise disjoint blocks of at least c_λ loglog X *consecutive actual primes*, all in class a, within [X,2X+o(log X)]. Each block has physical diameter at most
[
O_lambda!left(Q^{4/5}(log X)^{1/5}(loglog X)^{2/5}ight).
]
Put M=Q/2. In each block the half-gaps divide by M exactly and the sum of their quotients is at most
[
O_lambda!left(((log X)/Q)^{1/5}(loglog X)^{2/5}ight).
]
Consequently all interior iterated half-gap differences, through a depth which is a positive constant times loglog X, vanish modulo M on the entire supported row, and their integer heights after dividing by M never exceed this bound. Every divisor of M is tested on the same cells without assuming linearity of the absolute difference modulo odd primes: integer differences commute with multiplication by a fixed positive M.

## Parameter check in the published sieve

Write x=X/Q, L=log x and U=L/Q. Choose the number of candidate forms
[
K=leftlfloor kappa U^{1/5}/(log L)^{3/5}ightfloor
]
with sufficiently small fixed κ>0. Then K→∞, K≤L^(1/5), and log K is bounded above and below by positive constant multiples of log L (uniformly for fixed λ). The proof of Maynard's Theorem 3.3 uses forms Qn+a+Qb and a physical interval of length Y=O(η L), with η a small constant times K^(−4)(log K)^(−2). Equations (6.18)–(6.20) work with m=floor(c log K) for a suitable absolute c>0 and with n in [x,2x]; the possible exceptional modulus is handled in Maynard's setup, since Q≤L^(1−ε) with fixed ε>0. At (6.21) the candidate offsets left by the greedy sieve number at least a constant times L/(Q K^4(log K)^3). Our choice makes this at least 2K by taking κ small. This is all that is needed at (6.22): the subtract-K in the binomial lower bound leaves at least half the count. The paper's stronger convenience check ≥K² can be replaced by this ≥2K check without changing the proof. Indeed choosing K offsets among at least 2K admissible offsets loses at most factors exp(O(K²)) compared to (L/Q)^K, by the same binomial bound and the losses K^4(log K)^3 already displayed.

Now (6.24) gives ≫ x Q^(−K) exp(−C K^5) good enclosing intervals, up to fixed constants. We have K log Q=o(L) and K^5=O(U/(log L)^3)=o(L), so the count is X^(1−o(1)). Each successful interval gives a monochromatic consecutive block of the required length, not simply a cluster of primes in the class: the penalty at (6.18) excludes every prime in the marked window not coming from the candidate forms. An initial prime can occur in at most O(1+Y) enclosing intervals, and a greedy disjoint selection loses at most O(1+Y) further initial primes per selected block, using only the number of possible integer starts within distance Y. These logarithmic-size losses leave X^(1−o(1)). The diameter bound comes from substituting K into η L and using L∼log X. At the last step, adjacent absolute differences are bounded by the largest parent, so the maximum of the scaled triangle never exceeds the scaled input sum.

For example Q=2 lcm(1,...,floor(b loglog X)) with fixed 0<b<λ is permitted eventually by the prime number theorem for the logarithm of the lcm. Then the same small-diameter zero panels survive for all divisors, including every modulus up to floor(b loglog X). This does not force zero on the prime-2 wall, does not give an upper bound on the maximum run, and does not make the nearby nondivisible witnesses from other constructions occur in the same narrow span.
