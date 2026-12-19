# Cap-two cooling with Markov endpoint labels

Keep the iid endpoint locations of the [carry criterion](https://github.com/eliottcassidy2000/math/blob/b2927da08532c02315f71d32360ea6080743893c/research/gilbreath-iid-cooling-binary-carry-criterion.md): each site is an endpoint (0 or 2) with probability q, otherwise it is 1. Instead of choosing endpoint labels independently, start a fresh stationary two-state Markov chain in each endpoint run. Different runs are independent; all transition probabilities are positive. This is a random-tape control, not a result on prime gaps.

Let t→∞ with n q^(t+1)→s>0, and let w be binary popcount. The fair no-ceiling limit is exp(−(1−q)s/(2−q)).

* If the stationary endpoint labels are unbiased and the flip probability p differs from 1/2, the fair limit occurs iff w(t−1+e)→∞ for all fixed e≥0.
* If the stationary labels are biased and all transition probabilities are positive, the fair limit occurs iff w(t+e)→∞ for all fixed e≥0.
* The fully fair iid control has the fair limit on every depth sequence.

## Symmetric chain

Within a run write X_j for the endpoint bits and η_j=X_(j+1) XOR X_j. The η_j are independent Bernoulli(p). A ceiling cell at depth t traces an uninterrupted endpoint run of length t+1; within that run its indicator is the Pascal XOR D^t X with D=1+shift. Consequently D^t X=D^(t−1)η. The complete packet law is exactly the iid biased-label packet at depth t−1, with **the original** packet length and normalization n q^(t+1); only the inner Pascal exponent changes. Transfer to the geometric run average by the same renewal calculation as in the linked iid proof.

For example q=1/2, p=1/4. At t=2^k a fixed packet starts with a fair bit and has independent consecutive XORs with probability 3/8 of 1. Indeed D^(t−1) uses every index from 0 to t−1, consecutive XORs are η_i XOR η_(i+t), and unused bulk η's make the first bit asymptotically fair independently. The all-zero probability is (1/2)(5/8)^(J−1). At t=2^k+1 the packet consists directly of independent η_i XOR η_(i+2^k), and has all-zero probability (5/8)^J. The geometric averages are 4/11 and 5/11, respectively. The resulting no-ceiling limits are **exp(−7s/22)** and **exp(−3s/11)**, versus fair exp(−s/3). The run average uses P(J=j)=(1−q)q^(j−1). The finite replay checked 1,097,724 iterated-output sites across all binary tapes of widths 2 through 13, and summed all Walsh tests on packets up to length 12 at k=4,6,8.

## Biased stationary attractive chain

Use spins S=±1 and complement labels if necessary so μ=E(S)>0. Complementing all labels has no effect on any t≥1 output. Take any increasing set of support indices i_1,...,i_m, and let M_m be the expected product of their spins. The Markov property gives

    M_m = μ(1−λ^g) M_(m−1) + λ^g M_(m−2),   g=i_m−i_(m−1).

Starting from M_0=1 and M_1=μ proves M_m≥μ^m because 0≤λ<1. There is also a uniform upper bound |M_m|≤ρ^ceil(m/2) with some ρ<1 depending only on the chain. Choose a nonadjacent subset of at least half the support sites and condition on every other site of the run. The chosen spins are conditionally independent; strict positivity of transitions bounds the magnitude of each conditional mean by some ρ<1, uniformly over its one or two available neighbors. This also works at a run boundary.

Each Walsh character at depth t tests precisely the input support of (1+X)^t A, so it vanishes asymptotically exactly when that support size diverges. The same Pascal support estimate as in the linked iid proof converts this to w(t+e)→∞ for each fixed e; no assumption of independent endpoint labels is needed. Conversely if one e has bounded popcount on a subsequence, A=(1+X)^e gives a moment bounded away from zero. All moments are nonnegative, so this cannot cancel in the Fourier formula for the all-zero probability. The geometric run average and independent-run rare-event argument prove necessity and sufficiency. For λ<0, use the separate cluster argument below.


## Extension: negative second eigenvalue, with arbitrary strictly positive transitions

The same biased-label criterion holds for **every** stationary two-state chain with all four transitions positive, even when λ<0. Uniform upper damping from conditional independence does not use the sign of λ. The replacement for the failed positivity argument is **asymptotic** positivity of every fixed Walsh character along growing depths.

To see it, fix a nonzero packet test A=(1+X)^e B, with B(1)=1. On a subsequence where w(t+e) diverges, its moment tends to zero by the support bound. Otherwise pass to a further subsequence where the number of binary ones of t+e is bounded and fixed, and each occupied exponent either is fixed or diverges. The fixed exponents give a fixed low polynomial P=(1+X)^u B. All remaining exponents give 2^r copies of P at their subset sums, with r≥1 since t diverges. Distinct shifts differ by at least the smallest of the diverging powers of two; hence they form disjoint clusters with gaps tending to infinity. Finite-state Markov mixing makes the expectation of their product converge to M(P)^(2^r), which is nonnegative even if M(P) is negative. In particular, every fixed packet Walsh moment has nonnegative limit inferior. This also supplies its exact subsequential value whenever the occupied low exponents and r stabilize.

For the converse, suppose w(t+e) is bounded on some subsequence. Pass to one fixed parity of t+e and increase e by 1 if needed to make t+e even. The popcount stays bounded, since adding one can increase it by at most one. For the test A=(1+X)^e with this adjusted e, all Pascal support indices are even, so all successive spacings g are even and λ^g≥0. The product recurrence in the preceding section then gives a positive uniform lower bound μ^m, where m is bounded. For every fixed packet the other moments have nonnegative limit inferior; in the packet of size e+1, the indicated character raises the all-zero probability by a fixed amount. Nonnegative geometric weights and dominated convergence (or truncation) now give necessity for the scalar cooling probability as well as for packet fairness.

An example shows why the spacing step is needed: let P(+ to −)=3/8 and P(− to +)=3/4. Then μ=1/3 and λ=−1/8; the adjacent spin product moment is 0 and the lag-two moment is 1/8. At t=2^k+1, each individual output is asymptotically fair (two separated adjacent pairs give 0 squared). The XOR of neighboring outputs sees two separated lag-two pairs, and its moment tends to 1/64. The two-bit all-zero probability is therefore **65/256**, not 1/4, even though the one-bit check is exactly blind in the limit.
