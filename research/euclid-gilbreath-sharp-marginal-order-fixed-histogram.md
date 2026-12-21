# Exact marginal order for a Rule 90 apex on a fixed histogram

The [actual three-switch prime bank](https://github.com/eliottcassidy2000/math/blob/2bd7c7f8d343a2f1d6addd5a1e388104e60bc966/research/cauchy-gilbreath-actual-prime-three-pair-marginal-bank.md) and [single-layer cut rigidity](https://github.com/eliottcassidy2000/math/blob/75dd93296615b3d5925320a8591541f5b395631b/research/cauchy-hidden-pairs-full-distance-layer-rigidity-and-switch-cubes.md) ask the same precise question: when does a fixed histogram make a high-order bit readable from lower-order marginals? [Atlas B02](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) keeps the marked sites separate from the weight.

Let x be a binary word of length n with exactly k ones, and S a fixed named subset of positions. The smallest order d such that the joint marginals on **all** sets of at most d positions determine the probability of odd parity on S, for every law on this slice, is
```
d = min(k, n−k, |S|, n−|S|).
```
This is an observation-order bound, not a bound on the number of named reads of a single input.

**Upper bound.** Parity on S is a polynomial in its |S| bits. On the fixed-weight slice, the complementary parity gives it up to the known sign (−1)^k, paying n−|S| instead. Also every individual word is the indicator that all of its k named one positions are one; this reads the whole distribution from degree k. Using the zero positions instead costs n−k.

**Sharp lower bound.** If d>0, choose d disjoint pairs with one position in S, the other outside. Fix k−d ones and the remaining zeros at all unused positions, which is possible since both k and n−k are at least d. In each pair put exactly one 1, independently choosing its side. Split the 2^d outputs by switch parity. A test of at most d−1 sites misses an entire pair, and flipping it pairs the two restricted banks. Yet the chosen statistic has constant and opposite parity in the two banks, since every switch flips the count on S. Thus the lower bound holds even for banks with the same unordered contents in every chosen pair and arbitrary prescribed fixed filler. The support 2^d is sharp for nonzero signed marginal trades by the same restriction induction as in the [cut proof](https://github.com/eliottcassidy2000/math/blob/24e1998fff1ba69ca7436a97fb21796c8f7e8d3c/research/euclid-two-hidden-pairs-24-nonunique-seven-switch-trade.md).

## Consequences for absolute differences of two-valued gaps

For depth t≥1, let n=t+1 and write gaps as A or B>A, with k copies of B. After one absolute difference step all entries are 0 or B−A, and later steps are XOR after division by B−A. The apex is therefore B−A times the Pascal-row parity, where |S|=2^popcount(t). This yields the exact threshold for synthetic two-valued tapes with any fixed histogram:

- t=2^r: two named gap marginals suffice, and single-gap marginals can fail when both values occur at least twice.
- t=2^r−1: the histogram alone determines the apex. Every position occurs in the mask.
- t=2^r−2: at the near-balanced histogram k=2^(r−1)−1, the exact threshold is k, not a bounded marginal order. For r=3 the [consecutive-prime examples](https://github.com/eliottcassidy2000/math/blob/2bd7c7f8d343a2f1d6addd5a1e388104e60bc966/research/cauchy-gilbreath-actual-prime-three-pair-marginal-bank.md) already attain the three-way threshold. The all-prime assertion at r=4 remains open for the seven-switch family.

The reasoning applies unchanged to any binary linear readout on a fixed-weight slice. It does not apply to the original integer prime-2 wall, nor to later nonbinary levels without some separate way to recover their carries.
