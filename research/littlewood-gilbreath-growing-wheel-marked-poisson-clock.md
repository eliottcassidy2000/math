# Every fixed periodic Gilbreath parity tape has the same growing-wheel speed

The [wheel-through-19 bound](https://github.com/eliottcassidy2000/math/blob/1a4aa441968630e195d5992729a6fff09c4a849b/research/gilbreath-alternating-gap-bits-synchronizing-wheel-through-19.md) gives a sharp finite-wheel linear cost for alternating half-gap bits. The [periodic reset theorem](https://github.com/eliottcassidy2000/math/blob/540b824f76fd313cf12a3cb968ec576563327db6/research/gilbreath-every-periodic-parity-tape-has-a-wheel-reset.md) supplies synchronizing words. Here is an asymptotic that does not need a reset: **as the primorial wheel grows, every fixed periodic binary target retains asymptotically half of the reduced residues under greedy subsequence matching.** The binary letters are the actual colors mod 4. In particular the optimal wheel span per *pair* of alternating half-gaps is asymptotic to **4 e^γ log y** on the wheel through y. This is not a bound that can be applied on a moving prime scale without a uniform transient estimate.

## The period average can be localized

Write ρ=∏_(p≤y)(1−1/p), Q=4∏_(3≤p≤y)p, and color each eligible integer 1 or 3 modulo 4. A fixed target word W has period m. Lift its phase to an integer h: a letter updates h to h+1 if it matches W at phase h, and keeps h otherwise. This is a nondecreasing map satisfying F(h+m)=F(h)+m; these properties persist for any concatenated input. Consequently displacement over any input block changes by at most m under a change of initial phase.

Let R_y be the long-run match rate per unit integer length. It exists because repeated scans of one wheel period act deterministically on m phases; the phase eventually cycles. It is independent of initial phase by the displacement bound, and independent of the starting point in the wheel because deleting a fixed initial segment only shifts the initial phase. For any H, compare a long scan to its consecutive H-blocks, resetting phase to zero in each for comparison. For each integer starting residue r modulo Q the difference between the real and reset counts on any block is ≤m. Average this comparison over r; each reset H-block then has a uniformly distributed start modulo Q. Thus, writing G_H for the reset block count,
```
|H R_y − E G_H| ≤ m .
```

## The marked reduced residues have a local Poisson limit

Fix λ>0 and take H=floor(λ/ρ). With a uniform starting residue modulo Q, the reduced residues in that window, on the scale ρ times distance, tend to a Poisson process of rate 1 split independently into the two colors with probability 1/2 each. The unmarked statement belongs to [the CRT Poisson theory](https://people.kth.se/~kurlberg/eprints/crt.pdf); the mod-4 marks can be kept in the elementary singular-series average as follows.

Condition on the starting residue mod 4. In a fixed list of windows of lengths proportional to H, prescribe an offset in each and its required color, and take k distinct offsets h_1,…,h_k. Each coordinate is thereby in a prescribed class modulo 4. For a uniform start at the remaining odd primes the probability is ∏_(3≤p≤y)(1−ν_p/p), where ν_p is the number of distinct offset classes mod p. Divide by (2ρ)^k to form the normalized singular series.

Take z=c log H with a fixed sufficiently small c>0 so the product P of odd primes at most z is O(H^(1/2)); this follows from a Chebyshev upper bound. For fixed k the local normalized product past z is 1+o(1), uniformly over all distinct offset tuples. The primes at which no offsets collide contribute factors 1+O_k(p^(−2)). At collision primes the excess logarithm is O_k(1/p). For each nonzero offset difference d of size O(H), the sum of 1/p over p>z dividing d is at most log(O(H))/(z log z)=o(1), by multiplying those prime divisors. This proves the uniform tail bound.

For p≤z, average the product over all k-tuples of offsets uniform modulo P. At each prime its normalized mean is exactly 1: choose the k offset residues independently, and first average over an auxiliary translated zero to get (1−1/p)^k. The CRT multiplies those means. Each offset restricted to a class mod 4 is still asymptotically uniform modulo P in any fixed positive-proportion subwindow, with entrywise relative error O(P/H). The small-prime product is bounded by ∏_(3≤p≤z)(1−1/p)^(−k)=O_k((log z)^k). Hence excluding coincident offsets changes the average by o(1). The normalized series averages to 1 in every such marked, ordered box.

The mixed factorial moments of counts in disjoint location/color bins therefore tend to those of independent Poisson variables, with mean one half of each bin's scaled length. This gives the claimed marked process (and bounded second moments). To recover the word in chronological order, divide the window into J equal bins; the probability any bin has two or more entries is O_λ(1/J) in the limit, by the same second factorial moments. The original number of reads is at most the total number of entries, with bounded second moment, so truncation and then J→∞ transfer the expectation E G_H. In the marked Poisson limit the chronological letters are independent and fair. At each entry, conditional on the past and the number of entries, the next letter matches the current target phase with probability 1/2. Therefore E G_H→λ/2.

## Consequence and limitations

From the block inequality, for each fixed λ,
```
limsup_(y→∞) |R_y/ρ − 1/2| ≤ m/λ .
```
Send λ→∞. Greedy matching realizes the shortest available prefix for any fixed initial phase; shifts of initial phase or origin do not change the long-run slope at fixed y. If c_i is the color bit of the i-th chosen odd number, its half-gap parity is c_i XOR c_(i+1). Alternation corresponds to the periodic target 0011 up to a rotation or complement. Thus at fixed y the large-run optimal span per gap pair is 2/R_y, which is (4+o(1))/ρ ∼ 4 e^γ log y as y→∞ by Mertens' product theorem. The same speed applies to any fixed periodic half-gap word, after integrating its parity to a periodic residue target, doubling the period if necessary.

The order of limits is important: first many matched steps at fixed wheel, then increasing wheel size. This gives a sharp asymptotic slope in the wheel model and only a fixed-wheel obstruction for real primes. It neither asserts attainment by primes nor replaces the missing uniform arithmetic or Hardy–Littlewood cancellation estimates.
