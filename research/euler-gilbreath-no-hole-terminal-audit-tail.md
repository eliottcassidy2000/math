# Terminal fringe audit for bounded Gilbreath rows

For a nonnegative integer row of length n capped at H, form its right fringe c under adjacent absolute differences. Read from apex upward. Reject if the next value c exceeds one plus the sum already read; accept as soon as that sum reaches H−1, or when the top is reached. This decides the no-hole criterion c_j ≤ 1+Σ_{i>j}c_i exactly, since all unread values are at most H. Caps zero and one need no reads.

If input parity bits are independent and each specified bit has probability at most q<1, the probability of needing more than k fringe reads (k<n, H≥2) is at most

    min(1, q^k Σ_{j=0}^{H−2} binom(k,j)).

Indeed the parity fringe is an invertible triangular Pascal transform of input parity: coefficient 1 at the newly included left endpoint in every row. The last k fringe parity forms have rank k. Choose pivot coordinates and condition on the other coordinates; any terminal parity word has probability at most q^k. The audit stops if H−1 ones have appeared, so the tail is bounded by the number of words with fewer ones. For fair parity the terminal words are exactly uniform and the bound is a binomial lower tail. For fixed H this yields O_H(log(1/η)) exact fringe reads except with probability η, uniformly in n.

This combines [the last-odd locator](https://github.com/eliottcassidy2000/math/blob/7318a260ba67691451cd1f529b6cda4abfd5f6bd/research/shannon-gilbreath-cap-two-three-last-odd-append-test.md) with [the partial-column certificate](https://github.com/eliottcassidy2000/math/blob/1ce0ae708a491a135ae47ae9de2bc758a729dd03/research/littlewood-gilbreath-full-append-interval-through-30-million.md). It counts exact fringe reads, not source-cell queries. It does not certify that a particular append falls under the maximum, nor assume independent prime half-gap parity.

## Dyadic pooling makes biased input almost fair at the terminal fringe

Suppose 2^m divides n, put B=2^ceil(log2 k), and take 1≤k≤B≤2^m. Index the input parities x_i from the right, starting at 0. The fringe parity c_j is XOR of x_i over bit-subsets i of j. For j=n−k,…,n−1, write j=(n/B−1)B+t. Lucas's bit rule then factors the parity calculation exactly:

    z_a = XOR of x_{vB+a} over v bit-subset of (n/B−1);
    c_j mod 2 = XOR of z_a over a bit-subset of t.

The B pools have disjoint supports, each of size L=2^popcount(n/B−1). Thus independent input bits with absolute sign mean at most ρ yield independent pool bits with absolute sign mean at most ρ^L. The k readouts at the terminal fringe are k independent linear forms of those pool bits in the rank sense (they are k rows of the invertible B-by-B Pascal matrix). The earlier bound improves exactly as a bound to

    min(1, ((1+ρ^L)/2)^k Σ_{j=0}^{H−2} binom(k,j)).

Also the whole k-bit vector is within kρ^L/2 of the fair uniform law: choose k pivot pools, couple each to an independent fair bit at mismatch probability at most ρ^L/2, and condition on the nonpivots. The invertible map on the pivots preserves the uniform target. For n a power of two, L=n/B, so any fixed terminal bank becomes exponentially close to fair even if the input bits are biased. The bit-subset pooling factor, not the sheer number of rows, is what gives this improvement. No mixing is claimed without the independent-input hypothesis.
