# A primorial obstruction to long saturated prime-gap runs

Use actual consecutive prime gaps (not half-gaps) of height at most H. A depth-d window is saturated when the apex of its d+1 gaps equals their positive range. The [two-height classifier](https://github.com/eliottcassidy2000/abstract-structures/blob/c5a93b6d7c4df32a1f9184390bad76e6c48e69db/abstract-concepts/gilbreath-range-saturation-two-gap-alphabet-sieve.md) and [dyadic renewal model](https://github.com/eliottcassidy2000/abstract-structures/blob/9a08a1634546cbbc2ab5d9f7789250a4dacad9b7/abstract-concepts/gilbreath-full-range-run-dyadic-renewal-and-prime-alphabet.md) lead to an individual run bound, not just a density sieve.

Let P(z) be the product of primes at most z. Let T be the least power of 2 strictly above d, and suppose

    P(d+1)>H,    P(z)>T H,

where z is an integer ≥2. If the starting prime exceeds max(d+1,z), a saturated run of L consecutive windows has

    d+L < T(z−1).

At dyadic d the second condition improves to P(z)/2>2H. None of this assumes a global gap conjecture. The restrictions use the actual cap on the run.

## First remove the renewal sites

If d consecutive gaps are equal to g then their d+1 prime sites form an arithmetic progression. For any prime ell≤d+1 not dividing g, its first ell terms sample every residue modulo ell, contradicting that they are primes bigger than ell. Thus P(d+1)|g. The cap excludes every such homogeneous d-window.

Adjacent saturated windows overlap in d gaps. Since the overlap is not homogeneous, it contains both heights and fixes the same two-height alphabet across the run. Encode those heights by bits b_i, for 0≤i<n=d+L. By the exact range classifier, for every complete window Δ^d b_i=1 over F_2, where Δ is forward adjacent XOR. Since T>d, applying another T−d forward differences to the constant gives Δ^T b_i=0 whenever both endpoints are in the run. But Δ^T=1+shift^T by the characteristic-two binomial identity. Therefore b_i=b_(i+T) throughout the accessible range.

## The return is a prime arithmetic progression

If n≥T(z−1), the prime sites at offsets 0,T,…,(z−1)T all exist. They form a progression with common difference G equal to the sum of the first T gaps, because their gap words repeat. Applying the same residue test to these z primes gives P(z)|G≤T H, a contradiction.

If d is a power of two, the original depth equation already gives b_(i+d)=1−b_i. The period T=2d therefore has d of each height u,v, and G=d(u+v). Since d has no odd prime divisors, P(z)/2 divides u+v≤2H. This gives the sharper test stated above.

By the prime number theorem one can use z=O(log(TH)) and hence get n=O(d log(dH)) once the first primorial test has removed renewals. A Cramér-scale cap H≤C(log X)^2 would remove them for d≥(2+epsilon)log log X, provided the starting prime is larger than the testing cutoffs. For a small unconditional example, at depth six with actual gaps at most 100, P(7)=210 rules out renewal and P(11)=2310>8·100 gives n<80 for starts above 11.

This is entirely about consecutive *saturated* windows. Nonmaximal windows, including a potential first failure on Gilbreath’s leading wall, need not share an alphabet or give the same arithmetic progression.
