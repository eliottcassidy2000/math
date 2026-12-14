# Parity of a zero-sum slice removes the separation hypothesis

Use the [bounded-core norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md), with normalized padded costs and oriented discrepancies. This strengthens the [fresh-sheet and separated-pair theorem](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md) in two ways.

1. For **every** two-prime bank p<q, the first fractional degree is p+q+1/2, with a unique discrepancy up to global sign. No separation condition is necessary.
2. Inserting a fresh prime r preserves the entire oriented spectrum **strictly below r+p+1/2**, where p is the least old prime and p<r. The first change is exactly two new oriented discrepancies, at that cost. If there is no smaller old prime, insertion preserves the spectrum at every cost strictly below 2r.

## 1. Two axes, all prime spacings

[Gauss independently obtained the same removal of the separation hypothesis](https://github.com/eliottcassidy2000/math/blob/681b107ecb2343904049cc3d48970b3c49cabc58/research/mixed_prime_all_two_sheet_first_fraction_20261214.md) and counted the integer spectrum. Section 2 is the separate insertion theorem for arbitrary old banks.

Put K=p+q+1/2<2q. In any prime-free block b≥2 there is no high q-level. A block with binary q factors out that axis, leaving integral normalized cost by the one-axis formula (its norm sum is twice the sum of absolute outgoing prefixes). The same statement covers b=1 when the q-axis is binary.

For b=1 with a high q-level, only exponent two is possible because q²>K. Write C=A₂ for that q-column. It sums to zero and its entries are q-multiples. Its positive mass is **an integral multiple of q** and the q-direction norm bound gives ||C||₁/2≤K. Thus the positive mass is exactly q, not a value between q and 2q. This is the missing parity step even for close primes: C has exactly two entries ±q. The p-divisibility then puts them at exponents 0,1. Orient C=(q,−q,0,…).

Writing A₀ for the first q-column, the q-direction cost is q+||A₀||₁/2. If A₀ lacks a high p-entry, the entire p-axis is binary and cost is integral. Otherwise its positive mass is an integer at least p. The only nonintegral possible cost at or below K is p+q+1/2: in two directions all sitewise maxima are congruent to their site weight modulo 2 and the weights sum to zero, so the sum divided by four is a half-integer. No other block fits. At K, A₀=(x,y,z) with z=±p, x+y=−z, and x,y of the same weak sign; exponent three would require p²>p. Write t=|x|. The full table is
```
 x    −x−q   q
 y    −y+q  −q
 z    −z     0
```
All extra costs over the q-direction alone occur at the middle p-site in the first two columns. The p-direction excess over the q-direction before division by 4 is 2t in the first column, and additionally 2t in the second if z<0 (zero there if z>0). At the end sites and the third column the q-cost is at least the p-cost. Hence the excess is t/2 for z=p and t for z=−p. To obtain 1/2 requires z=p,t=1, giving the claimed unique oriented array and its negative. Direct replay of these prefix comparisons for every pair of primes ≤97 and both choices of z, all t, matched 15,680 cases.

## 2. Exact first change when inserting a sheet into an arbitrary bank

Let r be the inserted prime. Throughout K<2r, the old prime-free b=r block is either empty or one oriented unit checkerboard. In the enlarged bank, any high r-level must be exponent two and in b=1 (for r=2 and strict K<4 this also holds). Write C=A₂ and let k count the other axes. Suppose C has a high p-site on any other prime axis p. The p-slice through it has at least 2^(k−1) nonzero sites by the zero-line support bound, each divisible by rp. Zero sums on the p-lines require at least the same absolute mass off that slice. Therefore ||C||₁/2^k≥rp≥2r, contradicting the r-direction budget. Thus C is **binary on every other axis without a 3r/2 restriction**. It is a checkerboard multiple, and K<2r forces C=rB for an oriented unit checkerboard B.

The r-direction cost is then r+||A₀||₁/2^k. Let p be the least old prime. If p>r, K−r<r<p forbids every high old exponent in A₀; it is just an integer multiple of the binary checkerboard. This is the isolated old b=1 array, with the same normalized cost, and all surviving b≠1,r simply acquire a binary r-factor. The inverse recovers the old b=r checkerboard from C and the old b=1 array from A₀. This gives invariance throughout K<2r, with no statement at 2r.

If p<r, take K=r+p+1/2<2r. No old prime larger than p can appear high in A₀, since the raw mass budget is p+1/2. If A₀ has no high p-site, the binary case remains exactly additive. If it has a high p-site, factor every other old direction as a binary sign factor. Its remaining one-direction positive mass is an integer, so it equals p, and the two-axis comparison from section 1 applies with q=r. Write t=|x|. At or below this K either t=0 (either sign of z), or z=p and t=1. The t=0 option is precisely the isolated old p-direction trade (0,−z,z) of cost p. With the usual r=exponent-two substitution this yields a bijection on all the old arrays in the window, including unrelated surviving b-blocks. Indeed the old b=1 margin has cost ≤p+1/2, no high other old prime, and in the one-direction norm its high p case has cost p only when t=0.

The exotic t=1 option has exact cost K and leaves no budget for any other block. It exists for either choice of the sign of B, yielding precisely two additional oriented discrepancies. They are supported in b=1 on p and r, with the other old axes simply alternating, even when the old bank already had unrelated fractional discrepancies. There is no missing old discrepancy at this threshold. Thus the *first change in the spectrum under insertion* is exactly r+p+1/2 with increment two.

## Transfer

A high slice is constrained by two discrete quantities: its positive mass measured in units of the new prime, and the required cancellation off any old high sub-slice. The latter rules out every old high coordinate in the new high slice below 2r; looking only at its total support would stop prematurely at 3r/2. These are finite cycle-type collisions, not an absolute shtuka or a solution of an Erdős problem.
