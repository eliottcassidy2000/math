# Repunit moduli show the fixed-histogram CRT scale is sharp in order

The new upper bound for typical fixed digit histograms, with the suffix fixed, works uniformly through moduli exp(c k/log k): see [the sparse carry proof](https://github.com/eliottcassidy2000/math/commit/473d07102eaf52975099ed841c25b0b61bd23653) and [the independent short-code proof](https://github.com/eliottcassidy2000/math/commit/46865d6e35b5c6b3542110a16eceabe1ced61f44). The order k/log k in the exponent cannot be improved for **relative error uniformly over the allowed moduli and typical histograms**. This is an obstruction on integer fibers, not an estimate for primes.

## The obstruction

Fix b≥2 and a balance parameter 0<δ<1/2. For every sufficiently large L, set m=b^L−1 and take k=rL variable positions. There is a fixed 0/1 histogram with at least δk occurrences of each digit such that, even after prescribing any suffix, the relative root-mean-square error on its allowed digit-sum coset is at least

    (1/2) sqrt(L) exp(−C r).

Here C depends only on b,δ. In particular choose r=floor(log L/(4C)). Then log m is of order k/log k, but the relative RMS error grows at least as L^(1/4)/2. Hence some allowed residue has unbounded relative error. This disproves any all-moduli enlargement by an unbounded factor in the exponent k/log k; it does not decide the optimal constant.

## Proof: one slow character, L forced copies

Temporarily choose independent 0/1 digits with probability α of 1, where δ<α<1/2. The Fourier coefficient at h=1 of the unpinned block value modulo m is

    product_(j=0)^(k−1) [(1−α)+α exp(2πi b^j/m)].

The same L factors recur on every circuit, since b^L=1 modulo m. For any x the modulus of (1−α)+α exp(2πi x) is at least exp(−C_α ||x||²), by squaring and using α<1/2 to bound away from zero. The squared distances for a full circuit have bounded sum: use ||x||≤|x| and sum the geometric progression b^(2j)/(b^L−1)². Thus the coefficient is at least exp(−C r) in magnitude. Fixing a suffix multiplies a Fourier character by a phase and shifts the b-exponents by the suffix length; the same lower bound holds over the complete circuits.

Condition the independent digits on their histogram. Each conditional distribution is uniform over the permutations of that histogram. The total probability of a histogram failing the two δk conditions is at most exp(−c k) up to a constant, by elementary binomial concentration. By the triangle inequality, at least one typical histogram therefore has coefficient at h=1 with magnitude ≥ exp(−C r)/2, uniformly for sufficiently large L. The same histogram works for arbitrary suffix: rotating the k variable positions cyclically permutes the conditional ensemble and multiplies the unshifted block value by b modulo m, because b^k=1 there. The Fourier magnitudes at h=1,b,...,b^(L−1) are consequently all equal, and suffix conditioning preserves each magnitude.

With g=b−1, the allowed coset has D=m/g residues. The characters restricted to that coset are indexed modulo D. All L indicated characters are nontrivial and distinct modulo D: the positive powers displayed are less than D. Parseval says the squared relative RMS error is the sum of the squared magnitudes of the nontrivial Fourier coefficients, one per h modulo D. The L copies therefore give the stated lower bound.

Compare [the upper-sieve limit on actual-prime small-modulus mass](https://github.com/eliottcassidy2000/math/commit/c9873eae392b0a9529e54487fe33eda1bf4661a1): the newly enlarged uniform integer range is still subpower and does not carry the prime-weighted middle pool. The repunit obstruction says that a uniform pointwise theorem on all these histogram fibers cannot alone move that cutoff to a power of X. A structured exception treatment, sieve averaged over the actual radices, or a different signed pooling step would be needed.
