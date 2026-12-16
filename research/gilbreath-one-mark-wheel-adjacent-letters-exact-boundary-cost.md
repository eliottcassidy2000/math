# Chaining the two one-mark Gilbreath wheel blocks costs one address

The [independent-start theorem](https://github.com/eliottcassidy2000/math/blob/9e7a3e37dc0f47b7c70b66d6ad8f5e146f1dae6e/research/gilbreath-pascal-wheel-one-mark-exact-quadratic-construction.md) gives an exact two-letter threshold on one prime wheel. If the two blocks must instead be **adjacent on the same wheel**, with the second start equal to the first endpoint, the exact condition for R≥4 is
```
                          R+k−1 ≤ p−1.
```
Thus adjacency costs exactly one additional address relative to independent starts, even if the translations and residues of both letters may be chosen. For R=2 the condition is unchanged, namely k+1≤p−1. Here the filler is a unit normalized to 1, both blocks have k periods of common length R and a shared position of the single mark, and the two letters must be distinct mod p. The proof works for arbitrary integers R≥3 and k≥2, not just dyadic R,k. The assertion is only a wheel condition and does not realize actual consecutive prime gaps.

## Necessity: the interface restores a full filler run

Write j for the number of filler gaps before the mark. At every internal boundary between periods, the suffix and prefix have (R−j−1)+j=R−1 consecutive filler gaps. They therefore visit an interval of R residue addresses (include both endpoints). The interface between the two blocks restores the same full run: the last suffix of block one and first prefix of block two are adjacent. The distinct letters have distinct net returns, so at least one return Δ is nonzero. That block has k−1 internal boundaries plus the common interface at its start or end. They are k consecutive translates by Δ of the same interval. If k≥p the whole wheel is visited; otherwise repeated nontrivial cyclic translation grows a proper union by at least one point at each step, giving at least min(p,R+k−1) addresses. It can miss an address only under the stated inequality.

For R=2 every nonzero-return block already contains k+1 successive period-boundary addresses, giving the stated lower bound independently of the interface.

## Exact witness

Put the mark after one filler gap in every period. Make block one's return 0 and block two's return 1, by taking the marked gap as 1−R and 2−R modulo p. The second block starts at the same residue as the first, because the first return is 0. The first block visits the (integer-lifted) interval [2−R,1]; the second visits [3−R,k] when R≥3, including its two end runs. The union is [2−R,k], of length R+k−1. Choose the common starting phase so that the missed residue is zero. When R=2, the respective sets are [0,1] and [0,k], so the union has exactly k+1 values. These modular signed gaps can be represented by positive integers if needed; the theorem does not claim nested primality.

The adjacent threshold comes from restoring a boundary interval that neither standalone block was obliged to carry. This is a physical interface condition, unlike merely considering the two separate allowed address sets.
