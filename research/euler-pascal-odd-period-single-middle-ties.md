# One middle digit forces a complementary palindrome in every odd carry period

For an odd prime base q and cyclic block of odd length n=2r+1, suppose **exactly one digit is the middle digit** (q−1)/2. Then its two carry-parity eigenvalues have equal magnitude if and only if the digits on opposite sides of that marked center are complementary at every circular distance 1,…,r. Among ordered n-digit words with one middle digit this gives exactly n(q−1)^r tied words (including n=1). This counts blocks, not necklaces or primitively periodic blocks.

This extends the three-digit part of the [all-period phase classification](https://github.com/eliottcassidy2000/math/blob/b5ac4efbc5177e007d0b09df407c1f3a9274038f/research/hadamard-pascal-carry-all-period-irrational-oscillation.md). Multiple middle digits are not covered.

## Local trace test forces the next pair

Use the centered digits t=2d+1−q and matrices K(t)=[[t,q],[1,0]]. Their odd product has negative determinant, so tied magnitudes are equivalent to zero trace. The bounds give |t|≤q−1 and all t are even, with exactly one t=0. For n≥3 the trace is the cyclic matching polynomial: a vertex not covered by a matching edge supplies its t, and each matching edge contributes q. This follows by tracing the two-state matrix paths: visiting the second state forces an adjoining pair of transitions with combined weight q, while staying in the first contributes t. For n=1 the trace is just t.

The term with no matching edges vanishes because t=0 at the middle digit. Reduce trace/q modulo q. Only one-edge matchings survive, and only the two edges incident to the unique zero can contribute. Writing a,b for its two neighbors, the result is (a+b) times the product of all other nonzero centered digits away from those neighbors. Those factors are units modulo the prime q. Zero trace therefore forces a+b≡0 mod q. The sum is even and has absolute value at most 2q−2, so it must be exactly zero.

## Exact cancellation peels the pair without changing the test

Direct multiplication gives

    K(a) K(0) K(b) = q K(a+b).

Trace is cyclic, so when the neighbor sum is zero, remove the two neighbors, retain the unique K(0), and divide trace by q. The reduced odd block still satisfies the hypotheses. Induction down to the singleton forces the complementary condition at every distance; conversely that condition reduces the trace to zero. Counting chooses the unique marked location and one of q−1 nonmiddle digits on one side of each pair, with the other side determined. The full product is actually conjugate over the rationals to q^r K(0), since the cyclic block may be cut outside the outermost complementary pair, then peeled from its marked center outward. In particular every even repetition erases the phase exactly.

This gives an all-order structural rule for one marked zero in the formal Pascal carry clock, not a statement about prime gaps.
