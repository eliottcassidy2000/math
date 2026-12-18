# Average marked-prime weight of the span-65 pair, by signed spacing

For the two half-offset tapes
```
A=(0,2,15,18,29,32,54,65),  B=(0,2,14,20,27,33,54,65),
```
put S_A and S_B for the singular series of the doubled individual patterns, and let S(d) be that of 2A union 2(B+d), using only disjoint spans |d|>65. [The fixed-spacing comparison](https://github.com/eliottcassidy2000/math/blob/373f9e64f2b7330a63a024a93ec11d08ca0cf079/research/gilbreath-span65-joint-ordering-prime-cutoff.md) gives a ratio about 4.13 at the minimum separation. The mean across a signed residue class of spacings has a different, exact value.

As H→∞, on positive d≤H in each class r modulo 105 (or the corresponding negative ray),
```
mean S(d)/(S_A S_B) =
   70  if r=30;
   35  if r∈{0,45,75,90};
    0  otherwise;
```
with error O(1/log H) on the allowed classes. Averaging uniformly over all five allowed residue classes gives **42** on either ray. At absolute half-spacing 75, the order corresponding to d=−75 belongs to class 30 whereas +75 belongs to class 75, so the *class mean* already has ratio two. The rest of the ratio 4.13 is a fixed-spacing effect of additional primes. These are deterministic means of Euler products for marked sites, not asymptotics for actual consecutive runs or a claim of prime existence at any spacing.

## Local means and physical parity

Write a_p=|A mod p|, b_p=|B mod p|, and I_p(d)=|A mod p ∩ (B+d mod p)|. For odd p, the normalized local factor is
```
f_p(d)= (1−(a_p+b_p−I_p(d))/p)/((1−a_p/p)(1−b_p/p)).
```
Averaging I_p over d mod p gives a_p b_p/p by counting pairs of occupied residues, not pairs of marked integers. Thus the uniform local mean of f_p is exactly one. The physical doubling makes the p=2 normalized factor exactly two for every integer d.

The finite constraints fix f_3=3 and f_5=5 on each admissible class. At 7 the counts a_7=5,b_7=4 and the numbers of missing union residues for r=0,30,45,75,90 are 1,2,1,1,1. Multiplying f_7 by 2·3·5 gives 35,70,35,35,35. Modulo 11 and 13 every shift is allowed, as already verified in the [signed separation rule](https://github.com/eliottcassidy2000/math/blob/373f9e64f2b7330a63a024a93ec11d08ca0cf079/research/gilbreath-span65-joint-ordering-prime-cutoff.md#all-signed-separations-not-just-the-minimum), and p≥17 cannot be filled by 16 marks.

## Why the tail can be averaged on a half-line, not just in a formal CRT limit

Use y=c log H with sufficiently small fixed c>0. The standard elementary Chebyshev bound on the product of primes ≤y (from the central binomial coefficient) gives a period T for the truncated product including 105 with T≤H^(1/4) for H large. Its supremum is at most y^C for some constant C, by f_p≤1+O(1/p) outside the fixed small primes and the harmonic sum over all integers. CRT therefore gives its mean to an error O(T y^C/H) by counting each progression of period T.

For sufficiently large p, the logarithm of the omitted factor is O(p^(-2)) unless p divides one of the finitely many nonzero cross differences d+b−a, in which case it is O(1/p). Uniformly in the range, the sum of 1/p over such primes p>y is O(log H/(y log y)): each cross difference is O(H), so it has at most O(log H/log y) prime factors larger than y. Hence the tail logarithm tends uniformly to zero, and the error in replacing the tail product by one is bounded by a constant times the **absolute** logarithmic error.

To average that error against the nonnegative truncated product, use CRT between T and each prime y<p≤sqrt(H). A specified collision residue class mod p has weighted density equal to its truncated mean divided by p, with error O(T y^C/H) in the conditional average. This error is independent of p, because one sums the error for one CRT progression per truncated residue class, not per all p classes. There are at most 64 collision classes per p. After weighting by 1/p the main terms are bounded by O(sum_(p>y) 1/p²)=O(1/y); the cumulative rounding error is o(1/y). For p>sqrt(H) there are at most a bounded number of prime divisors per cross difference, so the reciprocal sum is uniformly O(H^(-1/2)). The generic p^(-2) part is also O(1/y). This proves the asserted O(1/log H) error. The negative ray uses the same proof with signed d, not an assumption that the two local orders coincide pointwise.

The same argument gives a genuine nonzero limiting variance within each allowed class. The second moment is its class factor squared times the convergent product over p>7 of E_d[f_p(d)^2]. Indeed E f_p=1 and E(f_p−1)^2=O(p^(-3)), since a generic collision has probability O(1/p). At a prime larger than every fixed pair difference and 64, some residues have a cross-collision and some do not, so its local variance is positive. Squaring the truncated factors changes only constants in the tail argument.

The [binary-site shift density](https://github.com/eliottcassidy2000/abstract-structures/blob/980e9855c6bb682f4941d6d02dc8ca166fcb3e9d/abstract-concepts/gilbreath-binary-site-shift-density-prime-wheel.md) varies a common gap slope and counts admissible shifts. Here the two tapes stay fixed, the signed separation varies, and the average is weighted by actual local occupation. Neither procedure counts intervening composite guards; that is the separate issue in the [conditional interloper calculation](https://github.com/eliottcassidy2000/math/blob/55fbb25be5d38aef01c3ad305ca3a0e833167be0/research/heraclitus-gilbreath-span65-consecutive-interloper-penalty.md).
