# The Pollock Bayes error has an explicit period-three prefactor

In the seven-symbol Frobenius model, let e_L be the optimum probability of choosing the wrong twist with equal prior probabilities. Set R=sqrt(2)/3 and sigma²=(log²(9/2)+log²2)/2. For L=3m+r with r=0,1,2, the [sharp exponential rate](https://github.com/eliottcassidy2000/math/tree/9390362450e0546bf087d284a94883c7bff6a161/05-knowledge/results/pollock_twist_chernoff_common_word_20261210) can now be made a full equivalent:

    e_(3m+r) ∼ [ 2 ((3−r)+rR) / (sigma sqrt(2πm)) ] R^m.

The nontrivial step is to eliminate the fixed-factor uncertainty caused by an observed word having multiple sign histories.

## Ambiguous words are exponentially negligible at the Bayes scale

Fix one compatible pair of opposite-twist sign histories and put D equal to their active difference positions. On the dominant histories D is one residue class mod 3. Under the normalized Hellinger weight for that difference phase, the first side's sign bits are iid fair: each active triple contributes exactly R regardless of the underlying bits, and the inactive local weight sums to one. Conditional on those bits, inactive observable symbols are drawn independently from their true local distributions. The other twist's sign bits are a deterministic translation of the same iid sequence and are also iid fair.

For two **same-twist** histories of one word, their difference bits satisfy d_(i+1)=d_i+d_(i−1) over F₂. This follows from the same symbol table: whenever the first signs differ, the second signs differ, and otherwise they agree. A nonzero difference sequence consequently has a phase of 011, so an additional history in either twist requires ambiguous symbols 0 or −2 at two thirds of the positions. At least L/3−O(1) of those sites are outside D. Retain a subset with disjoint three-bit neighborhoods, of size at least a fixed positive multiple of L. In the pair's tilted law their tests are independent, and each has a probability bounded strictly below one of emitting an ambiguous symbol, because the local sign distribution is fair and a positive fraction of local outcomes is not ambiguous. Hence the Hellinger mass of pairs for which either side has a second history is O(R^n θ^L), for a fixed θ<1 and n=|D|. Sum over both sides and the three possible differences. The constant-one opposite difference contributes at most R^L outright.

On every word with a unique history on each side, the resolved-pair overlap equals the observed overlap exactly. On the others both quantities are bounded by fixed multiples of the total pair Hellinger mass (at most four histories per side). Therefore the total observed overlap, up to an exponentially negligible error at the scale R^(L/3)/sqrt(L), is the sum of the three single-phase overlap formulas.

## The nonlattice local limit and the three phases

For one phase of length n active sites, the resolved overlap is R^n E exp(−|S_n|/2), with iid steps ±log(9/2), ±log 2, equally likely. The law is nonlattice: the ratio of the two magnitudes is irrational by unique factorization. Its mean is zero and variance sigma². [Stone's local limit theorem](https://www.jstor.org/stable/2238160) gives

    sqrt(2π n) sigma E exp(−|S_n|/2) → 4.

For example use the interval form on a compact range, approximate the continuous function by steps, and bound the tails by the uniform O(n^(−1/2)) unit-interval concentration from the earlier binomial proof. The integral of exp(−|t|/2) on the line is four. In L=3m+r there are r phases with n=m+1 and 3−r with n=m. Summing and dividing by two for equal priors gives the stated equivalent. In particular the period-three modulation is not an unresolved constant from hidden histories; it counts one extra compatibility test in exactly r possible alignments.

This is the exact model prefactor. The separate arithmetic relative-transfer theorem determines the windows where the same equivalent may be used for actual prime-field words.
