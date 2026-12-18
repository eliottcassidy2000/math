# Two named inverse-Pascal bits have an exact shared fixed-report budget

December 18, 2026. Extend [Euclid's one-coordinate watcher](https://github.com/eliottcassidy2000/abstract-structures/blob/04800ac01d822f92301bbbcbcbda9ab022711024/abstract-concepts/gilbreath-inverse-pascal-coordinate-fixed-adaptive-fault-budget.md). The binary word is arbitrary and available through within-lane pair XORs. There may be t wrong and e erased reports; repeated reads fail independently. The target is a pair of named parity values, not a Gilbreath integer-height bound.

Give each site its membership vector in the two target supports, of type 00, 10, 01, or 11. In each lane let n be the number of nonzero-type sites. The two outputs are both visible iff the XOR of all membership types in each lane is zero; otherwise complement that lane. Under this assumption the exact fixed cost is
    Σ_lanes ceil(n_l (2t+e+1)/2).
In particular at fixed distance D=2t+e+1, there is a cost for each *distinct* participating site and only one rounding term per lane, not per target.

## Named pairs and the exceptional triple

Write D=2t+e+1. A change at any nonzero-type site changes an output, so at least D queried reports must touch each such site. The two-site bound holds separately in each lane, giving the lower bound.

The lane visibility condition means that the counts of types 10,01,11 all have the same parity. Pair same-type sites, leaving no leftovers if all three counts are even and precisely one of each type if all are odd. Each pair independently encodes its joint contribution using D copies of one pair read. For a leftover triple, its two output bits are two independent pair XORs, and its three unordered pair reads are the three nonzero linear functions of those two bits. If D is even, use D/2 copies of each pair. If D is odd, use (D+1)/2 on two pairs and (D−1)/2 on the third. The minimum Hamming distance in this triple bank is D and its length is ceil(3D/2). The resulting full bank decodes all group contributions, hence both named bits, within the joint fault budget. The total in each lane is exactly the claimed ceiling.

Feedback for arbitrary lanes has the lower bound
    Σ_lanes ceil(n_l(t+1)/2) + t + e.
After starting with e erasures, give honest responses on a prefix that is shorter than the summed term. At least one lane has an essential site touched at most t times; flipping it changes the joint target. Answer from the alternate word for the last t positions, as in the single-coordinate adversary. Conversely, for t=1 one can read the matched pairs first by Euclid's repetition scheme, debiting a detected wrong report, and then use the fixed banks for the leftover triples with whatever fault budget remains. No exact feedback equality is claimed for lanes with triples.

## Example at the 127/128 seam

Read both coefficients in a 256-cell Rule 90 block with one lane. The 127-submask support is 0,…,127 and the 128-submask support is {0,128}. The overlap is exactly one site, giving sixty-three equal-type pairs and one exceptional triple. With one wrong report, the minimum fixed budget is **194**, rather than 195 from treating the two targets separately. Feedback lies between 130 and 131 by the preceding argument.

With *adjacent-only* reads there is a different exact answer. Adjacent comparison bits on a lane are independent input variables. For each target use the disjoint path expansion between its consecutive paired submasks, as in Euclid. A site in the union of the resulting edge sets is an essential *independent comparison bit*. If the union has K entries, the exact fixed cost is KD and the exact adaptive cost is K(t+1)+t+e: change one independent underprobed edge for the lower bounds and decode the union by sequential repetition for the upper bound. Here the address-128 coefficient uses all the first 128 comparisons, including the 64 used by address 127. Thus with one wrong report the exact adjacent-only budgets are **384 fixed and 257 adaptive**, the same as for reading address 128 alone.

This uses [the known-reserve reading model](https://github.com/eliottcassidy2000/abstract-structures/blob/5f79a26e7fb1d6f0bff1e883a93bf8d846df058c/abstract-concepts/gilbreath-tail-reserve-short-xor-certificates.md) for physical pair addresses, the [four-zero figurate grid](https://github.com/eliottcassidy2000/math/blob/235b911a2a73cb7f7ad7cedcd96587b1ee6fdd11/research/four-zero-figurate-grid-pythagorean-curvature-and-gilbreath-lucas-cutoff.md) for Lucas submasks, and the [Petersen mixed-fault frontier](https://github.com/eliottcassidy2000/math/blob/147c514ee8d0f0a48a20049df19d3218122e7524/research/hardy-petersen-two-local-adaptive-mixed-fault-frontier.md) for the distinction between fixed and adaptive observation. The pairing argument is for the parity tape; it assumes nothing about admissibility or prime realization.
