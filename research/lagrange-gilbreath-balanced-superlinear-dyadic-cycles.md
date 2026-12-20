# Nearly midpoint-balanced endpoints at superlinear dyadic depth

[Euclid's many-cycle construction](https://github.com/eliottcassidy2000/abstract-structures/blob/c79d217c5c6e40250bf745953300b3b36653f829/abstract-concepts/gilbreath-many-cycle-superlinear-admissible-depth.md) gives depth at least (1/log 4−o(1)) H log log H for growing odd half-gap caps H≡2 mod 3. The phase selected by the nonzero Lucas polynomial there need not have large endpoint score. By choosing the cap near an odd divisor of a dyadic depth, we preserve the depth scale and make the smaller endpoint distance **within H^o(1) of H/2**. This is an all-prime-admissible template result, not an actual-prime assertion.

## The exact endpoint read at dyadic depth

Let n be a power of two and write n=rH−δ with r odd and 0≤δ<H. Start the repeated half-gap cycle 1,…,H at a gap value a between 1 and H. There are n first differences, marked at every wrap H→1. Since n−1 has every lower bit set, the [cycle Lucas test](lagrange-gilbreath-near-top-cycle-walk-mod-three.md) reads **all** first differences. Thus the apex is H−2 precisely when the number of wraps is odd. There are r−1 wraps plus one if a>δ, so the active starts are exactly a=δ+1,…,H. The terminal gap of an active start is a−δ. The smaller endpoint distance to {0,H} reduces to min(a−δ,H−a). Therefore the exact best active score at this cap and dyadic depth is floor((H−δ)/2). The maximizing start is an integer next to (H+δ)/2. Direct cycle counting independently verified this formula on 45 small dyadic depth/odd-cap instances.

## Tune the cap without losing the common wheel

Let r tend to infinity through the odd integers, m=r+1, and use Y=16m²4^m and P=∏_(5≤p≤Y) p, exactly as in the many-cycle argument. Every cap H that is a multiple of P and is 5 mod 6 has an all-prime-admissible tape of m whole cycles. Indeed the period sum S=H(H+1)/2 is zero at each odd prime up to Y, so the square images agree there. At larger primes the same quadratic-character bound in Euclid's proof guarantees a common miss for the m translates, or all the images already agree if the period sum is zero. There is no upper constraint on the multiplier H/P in that argument.

Choose the smallest power of two n≥rP^r. Then choose the smallest H≥n/r with P dividing H and H≡5 mod 6. Such H lie in a progression of step 6P. Consequently
```
P^r ≤ H ≤ 2P^r+6P,     0 ≤ δ=rH−n < 6Pr ≤ 6rH^(1/r).
```
For all sufficiently large r this is the dyadic read above. Every phase of its n+1 gaps fits in the m-cycle tape, since n≤rH. So the active midpoint phase inherits full admissibility from the whole tape.

Finally log log H≤r log 4+O(log r) by the elementary bound log P≤Y log Y and log H≤r log P+O(1). Thus n≥(1/log 4−o(1)) H log log H. The score differs from H/2 by at most 3rH^(1/r)+1=H^o(1), since H≥5^r. This is smaller than any fixed positive power of H. Attaining the geometric ceiling to first order does not make the admissible tuple a consecutive-prime run.
