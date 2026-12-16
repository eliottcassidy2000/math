# The border runs cut the Pascal-mask prime-wheel threshold

For the [dyadic Pascal-mask first-hit lift](https://github.com/eliottcassidy2000/math/blob/09b5b97dfb87bc760fac189bfaf5dc515525a6ba/research/fermat-gilbreath-dyadic-submask-first-hit-and-two-block-prime-wheel.md), two blocks with letters distinct modulo the odd prime p cannot both avoid a zero cumulative address unless p divides the filler C, as soon as
```text
b > max(4(p−2), max[2u(p−u) : u a power of two, 1≤u≤p−2]).
```
Here b is the dyadic width. In particular **b>(p²−1)/2 and b>4(p−2) suffice**, compared with the previous bound of a power of two at least 2(p−1) times p−1. Starting residues for the two blocks may still be independent. This is a uniform obstruction to generating actual prime blocks by this lift; it makes no assertion that Gilbreath is proved.

## The border and the phase must be counted together

The positive gaps are C on unmarked cells and C+Ka on marked cells of a block with letter a. Suppose p does not divide C. A linear run of p−1 filler gaps is already fatal. If the mask has no missing binary digit, it consists entirely of ones. For the two letters the constant increments cannot both vanish modulo p, so legality forces b≤p−2 in this case.

Otherwise let u be the largest missing power of two in the Pascal support, and H=2u. The higher bits are all free, so the block is exactly N=b/H repeats of the H-column pattern; this uses nonwrapping j. In one period write f₀=f mod H for the last unshifted mark. The prefix and suffix filler together have length L=H−1−f₀≥u. At N=1, each of these two runs has length at most p−2 and b=2u≤4(p−2).

Now N≥2. Between consecutive periods there are N−1 full border runs of length L. They immediately force L≤p−2. Each such run gives L+1 consecutive residues with step C, and their starting addresses are translated successively by the period sum T(a)=HC+2^d Ka, where d counts free positions below H. At least one of the two letters has T(a)≠0 mod p: subtract the two equations, if both vanished, to force K then C to vanish. In that particular block, if a nonempty proper set is united with its translate by T(a), it grows by at least one, because a nonzero element generates the additive group of F_p. Thus the union of the N−1 border-run address sets contains at least min(p,L+N−1) residues. A legal block misses at least zero, so
```text
L+N−1 ≤ p−1,  hence  N ≤ p−L ≤ p−u.
```
This proves the bound. The sharper mask-specific obstruction is N>p−L. It counts an expanding intermediate address set, not just period endpoints. The latter only gave N≤p−1. This is the same finite-additive distinction as retaining the physical intermediate read along a marked residue tree: knowing the return phase does not describe which addresses have already been exposed.

For example, the legal b ceiling with p=5 is 12 (so b=16 already forces p|C, rather than b=32); with p=11 it is 56 (b=64 rather than b=512). These are sufficient cutoffs, not claims that all maxima are attained. At p=3 it reproduces b=8 as the first obstructed dyadic width. If there are at least p−1 marked cells, the same argument as in the source then forces p|K: on the unit source letter, successive marks would otherwise take every residue. Thus, for the concrete letters 1 and 3, C is divisible by the product of all odd primes simultaneously below the new threshold, and a dense mask incurs the same primorial in K. Gap parity is separate from this odd-prime obstruction. Neither divisibility alone rules out genuine prime gaps of arbitrarily large height.

The [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) separates knowing the period from knowing the physical reads; here the new cost is the contiguous border interval carried into every period.
