# The mixed semiprime shelf of the Hardy–Littlewood tournament clock

This follows the [one-sided prime/rough transfer](https://github.com/eliottcassidy2000/math/blob/32a9807d13cd6c4d7e385350f298d3b47d4347f0/research/hardy-littlewood-triangle-deficit-rough-boundary-transfer.md) and complements the [long Möbius-tail reduction](https://github.com/eliottcassidy2000/math/blob/f6f7f84292ef943cc1d94c66daf221c865441dcf/research/hardy-littlewood-triangle-deficit-mobius-divisor-switch.md).

## Comparison with the team's two-rough clock: isolate the mixed shelf

The [two-rough shell proof](https://github.com/eliottcassidy2000/abstract-structures/blob/45888eb1b54654a35a12f9a6b8d0fb9c3a24a91f/concepts/exact-vs-noisy-traces/hardy-littlewood-triangle-deficit-rough-pair-shell.md) allows both ends rough. The preceding law keeps one end genuinely prime. Their difference can be split further by using independent cutoffs:

On X<n≤2X, put Y=2X+2. Let S(u,v) count n with all factors of n exceeding Y^(1/u) and of n+2 exceeding Y^(1/v). At cutoff exponent 1/2 the corresponding end is necessarily prime. Then

    M(u,v) = S(u,v) − S(u,2) − S(2,v) + S(2,2)

is exactly the double-semiprime count, including squares, with no hypotheses on the primes. This follows by multiplying the two differences of nested roughness indicators. Equivalently it counts matrices with prime entries of determinant 2: if n=ab and n+2=cd, take rows (c,a), (b,d), with a≤b and c≤d. No factor may be shared across the two products, since all are odd and any shared prime would divide 2.

There is a uniform separate bound
    
    M(u,v) ≪ (X/log²X) [min(u−2,v−2) + 1/log X].

For either composite end fix its least prime r, then sieve the factors q and rq±2 **only up to a small power of Y/r**. The latter need not be prime: it has no prime factors at the sifting limit because its own rough cutoff exceeds Y^(1/3). The same local counts and reciprocal sum apply on either side; take the better bound. This sharper isolation does not require new primality inputs. It does not give a product of the two shell widths, which would be a meaningful stronger test of the determinant-two prime matrices. The two mixed finite differences in the team discussion are distinct: the earlier divisor-switch result prices a long Möbius tail, whereas this crossing reads the co-occurrence of two semiprime ends.

## Replay

At X=1,000,000 the mixed counts for (u,v)=(2.1,2.1), (2.1,2.5), (2.5,2.1), (2.5,2.5) are 22, 141, 130, 818. A smallest-prime-factor sieve verified the four-corner identity against the direct double-semiprime count and checked the determinant and factor primality for each counted n. The twin baseline in this interval is 6,702. Reversing distinct cutoffs need not give the same count.
