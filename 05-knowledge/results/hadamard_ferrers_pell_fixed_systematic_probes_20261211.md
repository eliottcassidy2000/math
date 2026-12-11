# One fixed physical address bit per signed Pell layer

Euler's signed Pell packing improves the unsigned radix exponents. Its apparent cancellation does not require either asymptotics or adaptive decoding. In a k-layer packet one can recover each layer's orientation by one fixed comparison on the middle rail.

Let b_(-1)=b_0=1, b_1=3 and b_i=2b_(i−1)+b_(i−2). Write S_N=1+X+...+X^(N−1), and for layer i set

    P_i=1−X^a+X^b_i,    a=b_(i−1) or b_i−b_(i−1).

Form Z=S_(b_k)∏_(i=1)^k P_i. Define the orientation bit as 0 for the smaller or 1 for the larger negative exponent. Then

    [X^b_(i−1)] Z = orientation bit i.

The reflected index l−1−b_(i−1), where l=deg Z+1, reads its complement. All 2k of these locations are distinct. The first k alone are optimal for noiseless binary reconstruction, and the paired 2k bank detects any one corrupted answer.

## Why the coefficient does not depend on any other layer

For every level h and N either b_h or b_h+b_(h−1), the polynomial S_N∏_(j≤h)P_j is binary and is a complete residue support modulo N. Induct for nonnegativity using Euler's decomposition

    S_N(1−X^a+X^d) = S_a+X^d S_(N−d)+X^(N+a)S_(d−a), d=b_h.

The nonzero new lengths are b_(h−1) and b_(h−1)+b_(h−2). The base has no remaining factors. For the binary assertion, reduce modulo X^N−1: multiplying S_N by any P_j leaves S_N, since the latter has total coefficient 1. After nonnegativity, at most one occupied coefficient with value one can occur in each residue. In particular the constant coefficient one excludes another term in residue zero.

For the reading at d0=b_(i−1), discard all factors with index greater than i: they start beyond d0 except for their constant terms. Compare S_(b_k) with S_(d0), multiplied by only the factors of index less than i. The latter polynomial has constant term one and coefficient zero at degree d0 by the residue rule. Restoring the one missing term X^d0 of the longer interval raises this coefficient to one, and no term above d0 affects it. The i-th factor's negative term cancels that one exactly when the smaller negative exponent was chosen. This proves the asserted bit. Reversing the full polynomial reverses each factor while keeping the interval unchanged, proving the complementary end read. The locations occupy opposite halves because l-1>2b_(k−1).

The words are therefore distinct by literal independent probes. Their reciprocal polynomial product, and hence pair-distance ledger, is unchanged by reversing any factors. The [exact height formula](https://github.com/eliottcassidy2000/math/blob/9c8cfea57c193d30b570327cd8a8e0a734af8b2c/05-knowledge/results/hadamard_ferrers_exact_autocorrelation_fiber_spacing_20261211.md) puts their different addresses at strictly different starting counts in one fixed two-clone response fiber. In the physical marked rail, the coefficient is the apex comparison with the named middle vertex at that offset. There are no coefficient operations or mirror transforms needed on the measured board.

Each witness is strong and has order 3l+3 with l=(b_(k+1)+3b_k−4)/2; the exact count follows by summing the Pell recurrence. [Replay](https://github.com/eliottcassidy2000/math/blob/db33f64a83789f38fac32ed4b77c095cabd65b91/03-artifacts/scripts/hadamard_ferrers_pell_systematic_probes_replay_20261211.cjs): 510 words through eight layers, all complete residue supports, and 7,172 systematic and mirrored reads.
