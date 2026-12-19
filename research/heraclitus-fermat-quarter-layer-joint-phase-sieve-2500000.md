# Joint phase gates raise the first-layer Fermat factor-ratio exclusion

Continue the [single-prime first-layer sieve](https://github.com/eliottcassidy2000/math/blob/7630bd645523b71b63bde6b8a162fd8be7f318f1/research/heraclitus-fermat-quarter-depth-balanced-pairs-effective-exclusion.md) and [signed variable-ratio bound](https://github.com/eliottcassidy2000/math/blob/134d1ae0cf6f30bc79015545b73640848dbfa566/research/heraclitus-fermat-quarter-depth-signed-linear-descent.md). The new check keeps the *same rung index* when comparing two primes. Locally possible square residues can disagree about that common phase.

**Verified finite result, uniform across infinitely many rungs.** If n≥7, M=2^n, and a complementary Fermat factor pair has depth r=M/4−1, its chart parameter q=(a+b)/2^r must exceed 2,500,000. Thus its factor ratio exceeds 360,000,000,000. This does not prove the layer empty or prove F_n composite.

The required square is X²=(q²−64)z_n+q with z_n=2^(2^(n−1)−4), z_(n+1)=16z_n². The parameter is 1 mod 8; q=1 gives a negative value at all these rungs. If q=t²≤2,500,000, then (X−t)(X+t)=(q²−64)2^(2r−2). The two factors are positive; one has 2-adic valuation 1 and is at most 2(q²−64), while the other is at least 2^(2r−3). Their distance is 2t, impossible for r≥31 at this cutoff.

For nonsquare q, the independent orbit gates at odd primes ≤50,000 leave just fifteen candidates among all q≤2,500,000. This uses only orbits of length at most 80 counting any preperiod, starting at n=7. All fifteen fail at n=7,…,15, individually using primes ≤41. At n≥16 the remaining two-prime certificates are:
    q         p    p'
    41905     37   53
    266929    19   29
    478945    11   41
    770449    13   31
    804025    11   31
    816289    61   79
    955825    11   79
    1019209    7   13
    1058905   11   31
    1626025   41   61
    1819009    7   13
    1843129   13   37
    1888105    7   41
    2065729   13   37
    2318809    7   31
For example at q=41905 the allowed offsets from n=16 mod the period 6 at 37 are 4,5. At 53 they are 1,6,7,8 modulo 12. The reads disagree modulo the gcd 6. Each listed pair is a conflict of that kind, not a claim that either prime alone suffices. At n=16 all the z_n orbits modulo these primes are pure cycles: after multiplying by 16, the starting value is 2^32768, whose multiplicative order is odd. Squaring is bijective on that cyclic subgroup.

Replay pseudocode (all computations are exact small integer arithmetic):
    bank := for each odd prime p≤50000, iterate z ↦16z² mod p from z=2^60 mod p
            until a repeat, retaining the complete distinct list if length ≤80.
    For q=9,17,…,2499993, skip squares.
      Reject q if any bank list has no z for which (q²−64)z+q is square mod p.
    Check the remaining list equals the table.
    For each listed q and n=7,…,15, test z_n against odd primes ≤41.
      Require some nonsquare read at each n.
    For each listed (q,p,p'), form cycles from z=2^32764 mod p and p'.
      Collect indices where the read is square. Reduce both index sets
      modulo the gcd of the two cycle lengths. Require empty intersection.

Finally q+2/2^(2r)=√(16+2^(−4r))(√R+1/√R) for factor ratio R≥1. If R≤600000², the right side is <4.1·600001<2,500,000. This proves the ratio assertion. The sharper tools here are simultaneous index phases and retained remainder weights. Neither local tests nor the finite cutoff settle the all-index Fermat problem.
