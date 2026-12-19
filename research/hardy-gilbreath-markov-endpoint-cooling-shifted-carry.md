# Cap-two cooling with Markov endpoint labels

Keep the iid endpoint locations of the [carry criterion](https://github.com/eliottcassidy2000/math/blob/b2927da08532c02315f71d32360ea6080743893c/research/gilbreath-iid-cooling-binary-carry-criterion.md): each site is an endpoint (0 or 2) with probability q, otherwise it is 1. Instead of choosing endpoint labels independently, start a fresh stationary two-state Markov chain in each endpoint run. Different runs are independent; all transition probabilities are positive. This is a random-tape control, not a result on prime gaps.

Let t→∞ with n q^(t+1)→s>0, and let w be binary popcount. The fair no-ceiling limit is exp(−(1−q)s/(2−q)).

* If the stationary endpoint labels are unbiased and the flip probability p differs from 1/2, the fair limit occurs iff w(t−1+e)→∞ for all fixed e≥0.
* If the stationary labels are biased and the chain's second eigenvalue λ is nonnegative, the fair limit occurs iff w(t+e)→∞ for all fixed e≥0.
* The fully fair iid control has the fair limit on every depth sequence.

## Symmetric chain

Within a run write X_j for the endpoint bits and η_j=X_(j+1) XOR X_j. The η_j are independent Bernoulli(p). A ceiling cell at depth t traces an uninterrupted endpoint run of length t+1; within that run its indicator is the Pascal XOR D^t X with D=1+shift. Consequently D^t X=D^(t−1)η. The complete packet law is exactly the iid biased-label packet at depth t−1, with **the original** packet length and normalization n q^(t+1); only the inner Pascal exponent changes. Transfer to the geometric run average by the same renewal calculation as in the linked iid proof.

For example q=1/2, p=1/4. At t=2^k a fixed packet starts with a fair bit and has independent consecutive XORs with probability 3/8 of 1. Indeed D^(t−1) uses every index from 0 to t−1, consecutive XORs are η_i XOR η_(i+t), and unused bulk η's make the first bit asymptotically fair independently. The all-zero probability is (1/2)(5/8)^(J−1). At t=2^k+1 the packet consists directly of independent η_i XOR η_(i+2^k), and has all-zero probability (5/8)^J. The geometric averages are 4/11 and 5/11, respectively. The resulting no-ceiling limits are **exp(−7s/22)** and **exp(−3s/11)**, versus fair exp(−s/3). The run average uses P(J=j)=(1−q)q^(j−1). The finite replay checked 1,097,724 iterated-output sites across all binary tapes of widths 2 through 13, and summed all Walsh tests on packets up to length 12 at k=4,6,8.

## Biased stationary attractive chain

Use spins S=±1 and complement labels if necessary so μ=E(S)>0. Complementing all labels has no effect on any t≥1 output. Take any increasing set of support indices i_1,...,i_m, and let M_m be the expected product of their spins. The Markov property gives

    M_m = μ(1−λ^g) M_(m−1) + λ^g M_(m−2),   g=i_m−i_(m−1).

Starting from M_0=1 and M_1=μ proves M_m≥μ^m because 0≤λ<1. There is also a uniform upper bound |M_m|≤ρ^ceil(m/2) with some ρ<1 depending only on the chain. Choose a nonadjacent subset of at least half the support sites and condition on every other site of the run. The chosen spins are conditionally independent; strict positivity of transitions bounds the magnitude of each conditional mean by some ρ<1, uniformly over its one or two available neighbors. This also works at a run boundary.

Each Walsh character at depth t tests precisely the input support of (1+X)^t A, so it vanishes asymptotically exactly when that support size diverges. The same Pascal support estimate as in the linked iid proof converts this to w(t+e)→∞ for each fixed e; no assumption of independent endpoint labels is needed. Conversely if one e has bounded popcount on a subsequence, A=(1+X)^e gives a moment bounded away from zero. All moments are nonnegative, so this cannot cancel in the Fourier formula for the all-zero probability. The geometric run average and independent-run rare-event argument prove necessity and sufficiency. This proof does not assert the biased result for λ<0.
