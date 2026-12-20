# Every shortest antidiagonal carry tie is a reflected word in prime base

Let q be an odd prime, h=(q−1)/2, and s≠0. Set m=ceil(|s|/h), D=mh−|s|, so 0≤D<h. The [sharp antidiagonal theorem](https://github.com/eliottcassidy2000/math/blob/f76095be8d1a271591006812a719b2e3cd6f4512/research/pascal-odd-tie-sharp-length-antidiagonal-ledger.md) gives shortest length 2m+1 for positional sums (s,−s) and constructs binom(m+D−1,D) examples with a terminal zero. In prime base these and their reversals are **all** shortest words. The exact ordered count is

    2 binom(m+D−1,D).

For s=0 the unique shortest word is the singleton zero. The classification here does not assume or assert the same behavior in composite base.

## Proof

By global sign reversal take s>0. On the m even positions of a shortest word, the deficits above −h sum to D<h. In particular every even digit is strictly negative. On the m+1 odd positions the deficits below h sum to h+D<2h, so at most one odd digit can be zero. There has to be a zero somewhere: reducing the trace of the product modulo q gives the product of the centered digits times an invertible power of 2, and every nonzero legal centered digit is a unit. Therefore there is exactly one zero.

By the [single-middle-digit theorem](https://github.com/eliottcassidy2000/math/blob/0ed49b0d95af1bc08f83c03be61401c5b69f44e1/research/euler-pascal-odd-period-single-middle-ties.md), the two neighbors of this zero in the cyclic word have to be complementary, and all the subsequent pairs do too. An interior odd position has two strictly negative even neighbors, so the zero cannot be there. It must be at the first or last position. For a terminal zero the pairs are precisely each odd digit and the negative of the reverse even digit; these are the reflected templates above. Reversal preserves both positional sums at odd length and converts the terminal zero to an initial zero. The two classes do not overlap because the zero is unique. Finally the even deficits are any weak composition of D into m parts: each part is automatically below h. This proves the count.

Thus at shortest length the capacity bound and the prime trace test force the reflection, rather than merely admitting one reflected construction. This is a statement about formal carry words, not prime gaps.
