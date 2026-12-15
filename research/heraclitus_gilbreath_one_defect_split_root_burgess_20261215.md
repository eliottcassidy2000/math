# Split discriminants in the one-defect Gilbreath recurrence

Keep the assumptions of [the triangular-window bound](https://github.com/eliottcassidy2000/math/blob/70e0e6ccefa02d83f19f371b96477949da9539ef/research/gilbreath_sparse_periodic_defects_smoothed_rectangles_20261215.md): q odd prime; all input residues nonzero; first absolute half-gap differences at a common nonzero residue; exactly one minority sign in the q-period, with at least one majority sign. This is a restriction on a residue model, not on arbitrary consecutive primes.

For the [standard one-defect normalization](https://github.com/eliottcassidy2000/math/blob/4c889a1de899747e2604ef4f47b2bc7234a10dcd/research/gilbreath_one_defect_periodic_kloosterman_and_exact_zero_gaps_20261215.md), rotate the exceptional sign to position q-1 and negate residues if required. Run the second-difference recurrence in both directions; this places any packet within an interval of the normalized recurrence without discarding terms. If x=r_0≠0 and v=r_1-r_0, the zero phases in block k solve

    j²+(2v−1−4k)j+2x=0.

Because x≠0, none of the roots is the exceptional phase j=0. The block has no zero iff chi((2v−1−4k)²−8x)=−1, where chi is the Legendre symbol.

## New split-root bound

Suppose 2x is a nonzero square. Let D be the least absolute positive representative of either square root of 2x. Let B(q) denote the largest length of an interval of consecutive residues on which chi is constantly +1 or constantly −1. If a packet contains J complete consecutive zero-free blocks, then

    J ≤ D(2 B(q)−1).

To see it, write s²=8x. After division by the square 16, the discriminant is a split monic quadratic in k. Its two roots differ by ±s/2=±D in F_q. After translating k and swapping the factors if needed, clean blocks form an interval I of J consecutive integers on which chi(u)chi(u+D)=−1. In particular neither factor vanishes. Along the chain u_0,u_0+D,... starting at the left endpoint, the first floor((J−1)/D)+1 adjacent pairs lie in the relation; there are floor((J−1)/D)+2 character values alternating. Take every other value. This is constant on a progression of step 2D, a unit modulo q; factoring out chi(2D) converts it to a constant sign on an ordinary interval of length at least ceil((floor((J−1)/D)+2)/2). Its length is at most B(q), giving the exact inequality. If J=0 there is nothing to prove.

A packet has at most two incomplete boundary blocks, so its input length is at most qD(2 B(q)−1)+2(q−1). The [Burgess character-sum bound](https://doi.org/10.1112/plms/s3-13.1.524) implies B(q)=O_epsilon(q^(1/4+epsilon)): a constant-sign interval has character sum of full length, while the Burgess bound with a fixed sufficiently large moment parameter is o(length) beyond that scale. Therefore the packet bound here is

    O_epsilon(D q^(5/4+epsilon) + q).

For bounded split-root separation the exponent is 5/4+epsilon rather than the uniform 3/2, and there is a power saving whenever D ≤ q^(1/4−delta), taking epsilon<delta. This is a seed-dependent branch only. The split/non-split flag is also visible in [the zero collision involution](https://github.com/eliottcassidy2000/math/commit/026f46f8c38a79e14340d3296ab8a417903df797): its fixed phases are precisely ±D. The analytic input is applied to one linear character along a progression, not to an unverified Burgess estimate for quadratic polynomials.

## Exact separate ceilings

[Replay](./heraclitus_gilbreath_one_defect_split_root_replay_20261215.js) checks the exact inequality by scanning block characters and independently computes the maximum zero-free gap at each seed using the phase-zero buckets. Changing v moves all zero-block labels by the same translation in F_q; it does not change the maximum cyclic gap. For each nonempty block it is enough to keep the first and last zero phases: there are at most two for x≠0 by the quadratic equation, and for x=0 phase 0 appears in every block with at most one other zero. The seam from the final to the initial block is included. Values below count *input residues*, not complete blocks.

| q | Split nonzero maximum | Nonsplit maximum | D=1 |
| ---: | ---: | ---: | ---: |
| 23 | 221 | 143 | 105 |
| 127 | 1541 | 1279 | 880 |
| 509 | 7657 | 8240 | 4240 |
| 1009 | 17063 | 19444 | 8394 |
| 2003 | 44207 | 39550 | 19751 |
| 4001 | 94651 | 124990 | 37224 |

At q=4001 the split maximum is 94,651 at x=3,537 (D=1,992); the full record 124,990 at x=185 is **nonsplit**, so this new branch cannot explain that record. For comparison D=1 allows 37,224, and all D≤floor(q^(1/4)) give at most 50,843 at that modulus. These are exact artificial residue ceilings, without a claim that any extremum appears amongst actual consecutive primes. The bound leaves nonsplit seeds and unrestricted signs open.
## Long majority arcs with several clustered defects

The exact reduction survives if the showing phase arc misses only m0 of the q phases. In the [general quadratic-arc coordinates](https://github.com/eliottcassidy2000/math/blob/70e0e6ccefa02d83f19f371b96477949da9539ef/research/gilbreath_sparse_periodic_defects_smoothed_rectangles_20261215.md), write the zero equation on that arc as (sigma/2)w²+(beta+Ck)w+gamma=0, C!=0. Require gamma!=0 and (beta+Ck)²−2 sigma gamma to have two distinct split roots in k, with least circular separation D. In a J-block window avoiding all zeros, only outside-arc phases can contribute roots of the extended quadratic. Every such phase has at most one zero block (the exceptional w=0 cannot be a root because gamma!=0). Therefore at most m0 distinct blocks have any root of the extended quadratic. Delete those at most m0 blocks; there are at most m0+1 consecutive runs with strictly nonsquare discriminant. The same linear-character lemma applies to each, proving

    J ≤ (m0+1) D (2 B(q)−1) + m0.

Thus the q^(5/4+epsilon) input bound also holds when the uncovered phase count and the split-root separation are both bounded. This is useful for bounded clusters of defects satisfying that split condition, but it does not treat arbitrarily scattered defects or replace the uniform triangular-window result.
