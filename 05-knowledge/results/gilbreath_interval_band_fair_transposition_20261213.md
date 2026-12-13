# An unknown-bias fair extraction from an asymmetric Gilbreath band

This is an unconstrained/rejection variant of the [AMM 12592
cross-shell work](https://github.com/eliottcassidy2000/math/commit/37e12e6767487e115eba8d82268d5591ebc83940),
not a change to its fixed-critical-value deadline problem. Use
the [cap-three Lucas interval polynomial](https://github.com/eliottcassidy2000/math/commit/c8275767cd0f4728c4504ca8832efb25c0b3f489)
H on n≥2 unseen independent Bernoulli marks z_i of unknown
bias θ∈(0,1). The parity chart, and hence its interval length
a, is given. An involution on coordinates accepts a word when
H changes under that involution and returns H on accepted words.
Fairness must hold in every Hamming layer, not just at θ=1/2.

**Result.** Reversal never accepts. A transposition with
positive acceptance exists except when a=n, or when a=1 and
n is a power of two. For every remaining chart an explicit
swap has one of three acceptance probabilities:
- 2θ(1−θ) when a=1;
- 2θ^a(1−θ) when a≥2, unless the selected intervals tile the
  whole cone as adjacent disjoint a-blocks;
- 4θ^a(1−θ)(1−θ^(a−1)) for that tiling case with a≥2.

These are probabilities for the constructions, not maxima over
all stopping rules.

## Why a middle-out balanced comparison works

For the swap of i and j, its difference polynomial is
(z_i+z_j)K, where K is the XOR of interval monomials meeting
exactly one of {i,j} with that coordinate removed. It is
independent of z_i,z_j. The two swapped words in each accepting
pair have the same Hamming weight and opposite output bits.
This is exact fairness for every common bias, and in fact for
any exchangeable law conditional on acceptance. With independent
bits, the acceptance probability is 2θ(1−θ)Pr(K=1).
The K-tests below can be read before the two selected coordinates
and from either end. Reversal fixes every H by Lucas interval
reflection. If a=n, H is the AND of all the marks; if a=1
and n is a power of two, H is their XOR. These functions are
invariant under every coordinate permutation.

For a=1 outside the excluded case use one selected and one
unselected singleton: K=1. For 1<a<n put s=2^v₂(n−a), the
first positive selected interval start. If s<a, swap 0 with s.
The first interval contains both slots; the interval starting
at s contains just s; no other interval meets either slot.
Thus K is one product of a−1 marks. If s>a, swap 0 with the
unused slot a between the first two intervals, again yielding
one product of a−1 marks.

It remains to handle s=a. Here all starts are multiples of a
and their intervals are disjoint. If they leave any gap, swap
0 with an unused slot, giving the same single product. If they
cover the cone, swap 0 with a in the next interval. The two
remaining products are disjoint and independent, so
Pr(K=1)=2θ^(a−1)(1−θ^(a−1)). This handles every chart explicitly.

The construction does not equate the actual prime marks with
independent coin flips. It pinpoints what additional comparison
the reversal-symmetric cap-three state actually allows.
