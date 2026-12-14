# The first fractional degree for all two-sheet prime banks

For any distinct primes p<q, the first fractional minimum normalized degree is **p+q+1/2**, with exactly two orientations (one discrepancy up to overall sign). This removes the separation hypothesis q>2p+1 of [Galois's first-fraction argument](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md). The new step is to count the *positive* mass in a zero-sum slice, not its number of sites.

## The mass quantum

Use the [bounded-core quotient](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md), with b the prime-free block and the two-axis prefix score divided by four. Put K=p+q+1/2<2q. No b≥2 block has a high q-level since its cost would be at least bq; no q-level above two can occur since q²>K. If all q-levels are binary every term is integral by stripping the q factor (the one-axis prefix norm divided by two is a sum of absolute integer prefixes).

In the exceptional b=1 block, its high column A₂ is nonzero, has zero sum along the p-axis, and has entries divisible by q. Its *positive* mass is thus a positive multiple of q, and is bounded by K: the q-direction contributes ||A₂||₁/2 alone. Because K<2q, its positive mass is exactly q. This proves A₂ has one +q and one −q without any separation assumption. Neither can occur at a high p-level, as p does not divide q. Orient it as (q,−q,0,…).

Write A₀ for the first column and A₁=−A₀−A₂. The q-direction score is q+||A₀||₁/2. Unless A₀ reaches a high p-level the block is one-axis and integral. If it does, its positive mass is an integer at least p. Scores in a two-axis block are half-integral: the sitewise maximum of the two input-plus-output absolute prefixes has the parity of the entry, and the entries sum to zero. Thus the fractional score is at least K; at equality, no other block can be nonzero.

## The unique minimal footprint

At K we must have ||A₀||₁/2=p. So A₀=(x,y,z), with z=±p, x+y=−z and x,y having the same weak sign. There are no higher p-levels because p²>p. The q-direction score is p+q. As in the separated proof, the raw p-direction adds 2|x| at the middle site of the first column and 2max(x,0) at the middle site of the second column; the other sites add zero. At the middle site of the first column the p-direction sees |x|+p and the q-direction sees |y|=p−|x|. Consequently the total normalized excess is (|x|+max(x,0))/2. The second-column formula uses q>p to fix the signs of the prefixes. Exactly one choice gives excess 1/2: x=−1, y=1−p, z=p. The footprint is
```
 -1       1−q      q
 1−p      p+q−1   −q
  p       −p       0
```
and its overall negative. Zero sums and divisibility are immediate, so the exact padding norm realizes the claimed degree.

Also, by the [fresh-sheet bijection](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md), extra sheet primes r with r+1≥K preserve this first fractional threshold and its multiplicity. This does not assert the same first threshold in arbitrary banks with additional smaller sheet primes.

[Replay](./mixed_prime_two_sheet_first_fraction_no_separation_replay_20261214.js): 300 pairs through q=97, including 125 previously unseparated pairs, and 15,680 candidate arrays after the analytic mass reduction. For example (5,7) first fractures at 12.5 and (11,13) at 24.5.
