# Parity of a zero-sum slice removes the separation hypothesis

Use the [bounded-core norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md), with normalized padded costs and oriented discrepancies. This strengthens the [fresh-sheet and separated-pair theorem](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md) in two ways.

1. For **every** two-prime bank p<q, the first fractional degree is p+q+1/2, with a unique discrepancy up to global sign. No separation condition is necessary.
2. Inserting a fresh prime r≥5 into any nonempty bank preserves the entire oriented spectrum **through r+2**, not just r+1.

## 1. Two axes, all prime spacings

Put K=p+q+1/2<2q. In any prime-free block b≥2 there is no high q-level. A block with binary q factors out that axis, leaving integral normalized cost by the one-axis formula (its norm sum is twice the sum of absolute outgoing prefixes). The same statement covers b=1 when the q-axis is binary.

For b=1 with a high q-level, only exponent two is possible because q²>K. Write C=A₂ for that q-column. It sums to zero and its entries are q-multiples. Its positive mass is **an integral multiple of q** and the q-direction norm bound gives ||C||₁/2≤K. Thus the positive mass is exactly q, not a value between q and 2q. This is the missing parity step even for close primes: C has exactly two entries ±q. The p-divisibility then puts them at exponents 0,1. Orient C=(q,−q,0,…).

Writing A₀ for the first q-column, the q-direction cost is q+||A₀||₁/2. If A₀ lacks a high p-entry, the entire p-axis is binary and cost is integral. Otherwise its positive mass is an integer at least p. The only nonintegral possible cost at or below K is p+q+1/2: in two directions all sitewise maxima are congruent to their site weight modulo 2 and the weights sum to zero, so the sum divided by four is a half-integer. No other block fits. At K, A₀=(x,y,z) with z=±p, x+y=−z, and x,y of the same weak sign; exponent three would require p²>p. Write t=|x|. The full table is
```
 x    −x−q   q
 y    −y+q  −q
 z    −z     0
```
All extra costs over the q-direction alone occur at the middle p-site in the first two columns. The p-direction excess over the q-direction before division by 4 is 2t in the first column, and additionally 2t in the second if z<0 (zero there if z>0). At the end sites and the third column the q-cost is at least the p-cost. Hence the excess is t/2 for z=p and t for z=−p. To obtain 1/2 requires z=p,t=1, giving the claimed unique oriented array and its negative. Direct replay of these prefix comparisons for every pair of primes ≤97 and both choices of z, all t, matched 15,680 cases.

## 2. Inserting r through r+2

Put K=r+2. The old b=r block, if occupied, is a unit checkerboard; its available reduced cost is below 2. In the enlarged bank the only possible high r-level is exponent two in b=1. For k other axes, its slice needs at least 2^k sites; the next possible support size is at least 3·2^(k−1), as in the [earlier insertion proof](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md). Because r+2<3r/2 for r≥5, only the minimal binary support fits. Equal magnitudes on that support and the r-divisibility force A₂=rB with a unit checkerboard B on the ordinary binary exponents of the other directions. Entries of magnitude r cannot be at high levels of those directions.

The r-direction cost now bounds the first slice by ||A₀||₁/2^k≤2. If all other axes are binary, A₀ is a checkerboard multiple of amplitude 0, ±1 or ±2; there is no additional padding. If A₀ has a high other axis, it must be a 2-axis: any high p-slice of an isolated zero-line array with normalized raw mass ≤2 costs at least p. All axes except 2 and r are binary, so section 1 applies with p=2,q=r. A high 2-slice costs exactly 2 in the r-only budget; the full norm is at most r+2 exactly when t=0, either sign of z permitted. This is exactly the isolated 2-direction trade (0,−z,z) of cost 2 in the old first block b=1. In particular no sign coupling to B is introduced.

Consequently replace the occupied old b=r unit by A₂=rB and put the old b=1 array in A₀; take A₁=−A₂−A₀. All surviving b≠1,r copy with the ordinary alternating binary factor. If the old b=r block is absent, extend all blocks by the binary r-factor. These rules invert uniquely and preserve orientation and exact cost on the entire window. This does not claim stabilization at the next half-step for arbitrary banks.

## What transferred

The marked-lattice principle is that a new high slice is constrained not only by its site count but by its **zero-sum positive mass in integral units**. The support gap does the work for general fresh insertion; the integral mass step is stronger in one remaining direction. Both concern finite Frobenius cycle-type collisions, not an absolute shtuka or a solution to an Erdős problem.
