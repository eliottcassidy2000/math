# All shift-sampled limits of bounded Pascal charge on dyadic windows

Start with [the archived address-versus-survival distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), [Euler's uniformly recurrent obstruction](https://github.com/eliottcassidy2000/math/blob/edf9582bbc5eb161b8a54c297c522809c9daee04/research/euler-gilbreath-uniformly-recurrent-dyadic-obstruction.md), and [the aligned block formula](https://github.com/eliottcassidy2000/math/blob/17fa1476746fdfb046996839836fc34d358fd563/research/lagrange-gilbreath-binary-background-markov-dyadic-variational-law.md). Here the readout is a law of all finite word frequencies, not existence of a single deterministic recurrent word. Work in the binary-background boundary-spike model, with at most K temporal Pascal charges. No assumptions or conclusions about prime-gap laws.

Take an eligible word of length 2^n and read consecutive bits starting at a uniformly random cyclic position. Fix K as n grows. **Every subsequential limit**, and only such a limit, has the following finite description (allow k≤K):
1. Choose k low Lucas masks f_(a_j)(i)=1[a_j is a bit-subset of i], and finite sets H_j of named high coordinates.
2. On independent fair bits on the union of the H_j, activate mask j exactly if every bit of H_j is one.
3. XOR the active low masks, then choose a uniformly random phase of their common dyadic period.

This is a mixture of at most 2^K dyadic periodic orbit measures. Its weights are not arbitrary. The activation indicators obey
```
Pr(all j in J activate) = 2^(-|union_{j in J} H_j|).
```
The labels retain dependent weights when two masks share high coordinates. Union counts give the exact mixed state probabilities by inclusion-exclusion. Empty H_j means a permanent mask. Duplicate (a_j,H_j) may be canceled.

## From any sequence to a finite mixture

By Pascal inversion, each word is exactly the XOR of at most K masks with indices in [0,2^n). Pass to a subsequence with a fixed number of masks, and label them in increasing index order. Pass again so each sequence of mask popcounts is bounded or tends to infinity. On the entire dyadic window a single mask is one at fraction 2^(-popcount), so masks of the second kind affect o(1) of uniformly sampled windows of any fixed width; discard them.

For the remaining masks, pass to a subsequence in which their popcounts and all low bits stabilize (each fixed bit eventually agrees with its limit). Since each popcount is bounded, every limiting low mask is a finite integer. Choose a moving bit cutoff tending to infinity below all still-unstable occupied positions, with the low masks below the cutoff exactly equal to these integers. Each occupied high coordinate has one of at most 2^k−1 nonempty incidence types: the subset of masks that request it. The counts of each type are bounded; after extraction they are constant. Renumber these coordinates once to get the fixed sets H_j.

On aligned blocks of the low cutoff length, the high activation is constant, and the low block is exactly the XOR of its active masks. The high bits of a uniformly random position are independent and fair, while the low phase is uniform and independent. A fixed-width sampled word crosses an aligned seam with probability o(1), including the overall cyclic seam. This proves the asserted convergence of each finite window law and hence the classification.

## Every listed mixture is realized

Given the finite low masks and finite named high sets, move the entire high bank to positions tending to infinity, leaving its incidence pattern unchanged. Choose dyadic window lengths covering those shifted positions and use exactly the k resulting Lucas masks. Pascal inversion certifies charge at most K, and the same seam argument supplies the desired law. No symbolic mixing assumption is needed.

**One-charge example.** Every limit is pure zero or a mixture of zero and a single masked orbit, with active weight exactly 2^(-h) for some nonnegative integer h. With h=0 one gets the orbit itself. In particular a nonconstant one-mask orbit cannot appear with an arbitrary stationary mixing weight when windows are complete aligned powers of two. Arbitrary prefixes need not have the same dyadic activation weights.
