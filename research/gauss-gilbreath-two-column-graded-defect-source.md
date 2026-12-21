# A two-column overlap defect is an exact Gilbreath source

This extends [Euler's 3-by-2 one-cell classification](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md) to every k-by-2 overlap and any deficiency, provided the overlap has more than k sites. The result keeps an exact source for the integer third row, not just the two shore counts.

## Defect-to-source theorem

Suppose n consecutive sites of an input admit two affine residual descriptions at different slopes, one using exactly k levels, the other exactly two, with k<n≤2k. Use every level at least once. Normalize the k-shore row by its own minimum lattice unit (the positive generator of its level differences); subtracting and scaling the affine part makes no difference to the second and later absolute-difference rows except this unit. Assume its literal third row in this unit is binary and nonzero.

Orient the index-normalized k-by-2 comparison board as A and A+d, d>0. Then necessarily **d=1**, and the normalized choices along the sites are a_i=i−b_i up to sign and translation, b_i in {0,1}. Put e_i=1[b_i=b_(i+1)], the indicator of an equal-shore bond. Then

    sum e_i ≤ 2k−n,
    third row at i = e_i XOR e_(i+2).

In particular the number of nonzero third-row entries is at most **2(2k−n)**. Every later row is exactly a Pascal/XOR propagation of this source; if S denotes the spatial shift the row at depth D≥3 is (1+S)^(D−1)e, cut to the available window.

**Proof.** After dividing the affine comparisons by the slope difference and translating, each used board entry is i=a+db, indexed by an integer site i. More than k occupied cells means some level appears in both columns, so d is an integer, and all a are integers. Set g=gcd(A−A) with positive gcd. Because a_i=i−db_i, the absolute second curvature is (d/g) times an integer and so is the difference of two such curvatures. A nonzero binary output implies d/g≤1. But A∪(A+d) lies in at most two classes mod g; it covers at least three consecutive sites, so g≤2. If g=2,d=2 it covers just one parity. If g=2,d=1, the chosen b is forced to alternate by parity, giving zero third row. Thus d=g=1. Now a_i is nondecreasing and its only repeats are the up-steps of b; there are exactly n−k up-steps. Down-steps differ in count by at most one. This leaves at most 2k−n equal bonds. Since consecutive *nonzero* increments of b alternate signs, its second absolute curvature is exactly 2−e_i−e_(i+1). Taking absolute differences gives the stated XOR identity, with no approximation or dropped carry.

The support bound is sharp whenever h=2k−n≥1 and n≥2h+5. Choose h interior equal bonds, with no two at distance 2. Indeed the n−5 available interior positions split into two parity paths, each with an independent set of size at least half its length. Take b initially 0 and flip at every other bond (that is, at every bond not selected). There are 2(n−k)−1 flips so there are exactly n−k up-steps and k distinct a values. All h sources put two pulses in the output and none cancel. This construction is a model witness.

## The one-cell classification and real prime witnesses

At n=2k−1 with nonzero third row there must be exactly one equal bond. Conversely take any position j in 0..2k−3, and make b alternate except for a repeat across that bond. The correct k-level choice is obtained by requiring exactly n−k=k−1 up-steps. There are 2k−3 actual changes, so the initial value must be 0, which yields k−1 up-steps and k−2 down-steps. Thus there are exactly 2k−2 oriented normalized k-shore shapes, up to overall sign and translation of the k-shore word, one per bond. The third row is the clipped pair of unit pulses at j−2 and j. They are distinct patterns for k≥4. At k=3 the four charts give only two pulse patterns, each twice. No such pattern is zero. In the physical prime half-offsets, either sign of the two-shore unit gives a corresponding orientation of the raw tape; the comparison slope can be adjusted accordingly.

An inclusive sieve through 30,000,000 finds all 12 raw marked bond-and-sign types for seven consecutive primes (k=4), latest of the first representatives ending at 10,897,763. For k=5 one marked type occurs in that range: the nine consecutive primes

    23631253 23631263 23631277 23631287 23631301
    23631313 23631323 23631337 23631347.

Their half-offsets are (0,5,12,17,24,30,35,42,47), which equal 6i−b_i with b=(0,1,0,1,0,0,1,0,1). They are also 5i+a_i with a=i−b=(0,0,2,2,4,5,5,7,7). Thus the levels really number two and five. The second row is (2,2,2,1,1,2,2), and the third is (0,0,1,0,1,0). In full prime units the rows scale by two.

Replay the census by stepping along every consecutive-prime window. Candidate two-shore slopes for the half-offsets come from the first two half-gaps: take their midpoint if their difference is two, or try either gap if their difference is one. Subtract the slope from every half-gap. Keep only lists with exactly one zero, all other entries ±1, and with the nonzero signs strictly alternating (even across the zero). The scan finds no eleven-prime case up to the stated cutoff; that is not an exclusion at larger primes.

## Structural comparisons

The comparison board is a tensor of a k-level alphabet and a two-level alphabet, but the information that survives to the third row is the *named defect position*. This is like the earlier [detuned branch clearing](https://github.com/eliottcassidy2000/math/blob/fb1d4ce6aba7f88debb27caf532a18ab8b96b111/04-computation/lean/TournamentH7/TournamentH7/LRCTwoDetunedClearing.lean) in that the two local constraints must be read on the same branch, and like a [period-versus-cokernel register](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel) in distinguishing a source from its image. Here the same source has both an ordinary counting budget and an exact Pascal image. None of this transfers a bulk estimate to Gilbreath's prime-2 wall.
