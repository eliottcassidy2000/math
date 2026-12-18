# Exact survival probabilities for nonzero cap-three gate tapes

In the binary-gate integer model, give the T+1 initial heights independent uniform values in {0,1,2,3}. Fix the T initial gate bits independently of these heights. This is a genuinely different law from [existence of a lift after seeing the gates](https://github.com/eliottcassidy2000/math/blob/4523ffc1c394c6761e6485cff887df948fb2f117/research/gilbreath-cap-three-exact-hot-lift-count-all-lengths.md).

A nonzero gate tape can lift hot only if it has a one-load phase. Use the notation from the existing criterion: the last all-one gate row is at depth d−1, n=T−d+1, P is the least power of two at least d, c is the potential-maximum residue class, and k is the number of submasks of n in that class, among addresses 0 through n. Then the **exact conditional probability** for the given tape is

    2^(−n−1) · [1 − (1 − 2^(1−d))^k] / 2.

It is zero if k=0, and every successful nonzero tape ends at height 2, never 3. This theorem deliberately leaves the all-zero gate tape separate.

## Parity rank and conditional independence

The previously proved integer criterion requires the entire pre-gate row at depth d−1 to be odd. Its parity is an ordinary (d−1)-fold adjacent XOR of the independent uniform height parities. This linear map onto n+1 bits is surjective: the coefficient of each next rightmost input in these successive output positions is one. The parity event therefore costs 2^(−n−1).

Condition on **any** compatible original parity vector. Each height still independently has one fair binary choice between its two values of that parity. At a potential maximum site, the d original heights in its all-zero gate cone must all be extreme (0 or 3) to reach 3. Given the parity vector, exactly one choice at each site is extreme; once made, the ordinary XOR is 1 by the prescribed pre-gate parity. Thus the corresponding 3-indicator is Bernoulli(2^−d). Different potential sites are in one residue class mod P≥d, so their height blocks are disjoint. In particular these indicators are independent even after conditioning only on the pre-gate parity event: conditional on any compatible full parity they already have the same product law.

The last all-one gate row and remaining zero rows leave height 2 precisely when the XOR over the k named potential sites is odd. This gives the displayed law, including d=1.

## Averaging over fair gates

Now take the T gates independently fair as well. For T=2^m, the **joint event of a nonzero gate tape and a hot lift** has probability

    2^(−2T−2) · [3^m + 1 − O(T log(2T))].

In particular its asymptotic is 3^m·2^(−2T−2), not the much larger optimally chosen-height probability of order 3^m·2^−T. This difference does not price the contribution of the all-zero tape.

For the proof, if p=2^−d and X is the number of successes among k Bernoulli(p) variables, 0≤kp−Pr(X odd)≤k(k−1)p², by comparing X with its parity pointwise. For each d, summing k over all distinct eligible phases counts each submask of n exactly once, or 2^popcount(n). Thus summing the first-moment approximation over d gives sum_(n=1)^T 2^popcount(n)=3^m+1 after extracting the common normalization 2^(−2T−2). The total missing contribution from d≤ceil(2 log₂(T+1)) is at most O(T log(2T)): the sum of k at each d is at most T+1. At larger d the relative error on each term is at most (T+1)2^−d, giving a lower-order error as well. The exact formula itself needs no asymptotics.

Independent exhaustive replay through T=6 checked every nonzero gate and every integer height assignment. For T=1,…,6, the numbers of successful (nonzero tape, heights) pairs are 2,12,36,128,336,880, and the numbers of nonzero tapes admitting at least one lift are 1,3,4,7,10,12.

The [same-address descent atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) keeps the potential site and its own d-input block named. The [shared-witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) suggests checking genuine block disjointness before using a product law. The [local-update atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) distinguishes the global parity condition from the remaining integer amplitudes. The model gives no distributional claim about prime-derived gates or heights.
