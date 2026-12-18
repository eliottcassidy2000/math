# Every rainbow leave on every odd Mersenne clock has a unique packing

This completes the [finite proof through nine steps](https://github.com/eliottcassidy2000/math/blob/35ab4f6e7c76df7ca759d60c6a145d66570bbb67/research/tournament-mersenne-rainbow-leave-placement-exact-small-clocks.md) for every odd m≥3 on a unit doubling clock of N=2^m−1 sites. Each prescribed rainbow order and physical start determines a unique maximum progression packing. Combined with the [necessary rainbow theorem](https://github.com/eliottcassidy2000/math/blob/4d4ecb16f6711bd2ea562413f818e33dc19a8a19/research/tournament-mersenne-all-optimal-progression-leaves-rainbow.md), this gives exactly N(m−1)! maximum packings per clock.

## The inverse expands into disjoint midpoint classes

Focus on the progression layer of step one; rescale any other layer to get the same argument. Translate the unique step-one edge of the positive rainbow walk to start at 0 and traverse it first. For i=1,…,m−1, let S_i be the integer start of the step 2^i in the unwrapped walk from 0 to N; thus the intervals from S_i to S_i+2^i tile [1,N] and each S_i is odd. Let F_i be the unknown progression indicator in **midpoint** coordinates of step 2^i, and E_i the desired pair incidence at that step in **pair midpoint** coordinates. For the cyclic indices,

    F_(i−1) = E_i − C_i F_i,
    C_i = T^(2^(i−1)) + T^(−2^(i−1)),   (TF)(s)=F(s+1).

At i=0 interpret 2^(i−1) as the inverse of 2 modulo N. This relation counts one long pair from the previous layer and two potential short-pair incidences from the current layer. As in the [integral clock inversion](https://github.com/eliottcassidy2000/math/blob/074004bf765bfbb5edaee110d324cdf0d8f76bca/research/tournament-31-progression-only-integral-smith.md), a full backward wrap from F_0 yields (2I+J)F_0=R; J copies the coordinate sum to every site. If the E_i were identically one, the constant part of R would be (1+2^m)/3=k+1, with k=(N−1)/3.

Now restore the holes. The contribution of a hole at step 2^i, i=1,…,m−1, has sign (−1)^i (one negative for the hole, then i−1 backward steps). Its support comes from C_1…C_(i−1). The shifts in that product are all signed sums of 1,2,…,2^(i−2), so they run once through −(2^(i−1)−1), −(2^(i−1)−3), …, 2^(i−1)−1. Since the pair midpoint of the hole is S_i+2^(i−1), the support is exactly

    S_i+1, S_i+3, …, S_i+2^i−1.

For i=1 the product of shift operators is empty and this list is the singleton S_i+1. The step-one hole has midpoint 2^(m−1) mod N. Treat it as i=m with S_m=0: its list is 1,3,…,N (where N represents residue 0), and the sign is (−1)^m=−1.

This is the missing binarity step. The first m−1 lists are disjoint and partition the even positions 2,4,…,N−1, because their intervals tile [1,N] with odd endpoints. The last list is precisely the complementary odd positions together with residue 0. Hence **every** coordinate of R receives exactly one unit perturbation of the appropriate sign; R is either k or k+2. Exactly k entries receive +1, since the contributing even i satisfy Σ 2^(i−1)=2+8+⋯+2^(m−2)=(N−1)/3. Therefore the unique rational F_0=(R−k)/2 is binary. After rescaling and translating around each marked step the same argument gives binarity of every F_i. Existence of the simultaneous rational solution follows from the invertible full-wrap matrix, so these binary layers satisfy the physical pair equations simultaneously.

Thus an arbitrary order of the rainbow walk only rearranges intervals; it never causes overlapping midpoint corrections. Choosing the step-one start and then the permutation of the remaining m−1 powers gives exactly N(m−1)! leaves and packings. For m=3,5,7,9 these are 14, 744, 91,440 and 20,603,520. The proof makes no primality assumption on N and works in any unit clock after rescaling. It neither asserts a mixed Steiner completion of the named 31-site reserve nor uses such a completion.
