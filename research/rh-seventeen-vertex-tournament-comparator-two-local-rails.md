# A seventeen-vertex tournament comparator for RH with two independent prime intervals

The [unweighted prime-area construction](https://github.com/eliottcassidy2000/math/blob/9d19491e4684be7caa10a00b47b3ca9b73979e48/research/rh-unweighted-tournament-two-triangle-counts.md) and [Euler's independent-block refinement](https://github.com/eliottcassidy2000/math/blob/3c2fed1a8edbfe05807d7728d2ecb7e4e4af0cd9/research/rh-unweighted-triangle-block-compression.md) retain natural output range. For a **one-sided certificate**, finite range suffices if every negative overflow forces rejection. This gives constant-size ordinary tournaments with no arithmetic shared between the two intervals.

**Theorem.** At every n≥2, construct two ordinary unweighted tournaments on 17 vertices. The first arithmetic rail reads only primes p≤n/3 and the second reads only primes n/3<p≤n. Each rail controls its own port reversals, without reading the other rail's sum or status. A strictly positive triangle-count difference certifies A(n)−4A(n/2)>0. RH holds iff that comparison is strictly positive at every sufficiently large prime n. This is not a faster prime-sum algorithm or a proof of the eventual comparison.

## Center at the zero of the kernel, not at an arbitrary split

Let E(x)=A(x)−x²/2. At the zero n/3 of the coefficient c_p, split the weight. Add the deterministic area n²/6 to the small-prime rail and subtract it from the large-prime rail. The two centered values are

    F_- = −3 E(n/3),
    F_+ = E(n) − 4 E(n/2) + 3 E(n/3).

The first uses just the first interval. The second uses just the second, since the individual prime coefficients below n/3 cancel exactly. The two values sum to D(n)=A(n)−4A(n/2), not to two separately normalized tests.

For completeness, the [archived explicit formula and half-prime theorem](https://github.com/eliottcassidy2000/math/blob/8fe6fc5c037f810b26f7c8a614a6734e7c0b0f54/05-knowledge/results/rh_prime_area_half_primes_and_quartic_moments_20261208.md) give on RH

    E(x)=−x^(3/2)(2/3+S(log x)+o(1)),  |S|<0.047,
    D(n)>0.16 n^(3/2) eventually.

Writing f_i=F_i/n^(3/2), the first line implies, eventually,

    0.35 < f_- < 0.42,      −0.26 < f_+ < 0.04.

For f_- the center is (2/3)/sqrt(3) and the error is at most 0.047/sqrt(3)+o(1). For f_+ the center is (2/3)(−1+sqrt(2)−1/sqrt(3)) and the error is at most 0.047(1+sqrt(2)+1/sqrt(3))+o(1). The cancellation at n/3 is why the known *integrated* error bounds apply: an arbitrary raw cut introduces a boundary term proportional to the unsmoothed Chebyshev error.

## Saturate asymmetrically, require strict acceptance

Choose Q=max(1,floor(n^(3/2)/13)), which uses only integer square root and division. In each rail compute a rational lower approximation L_i≤F_i<L_i+1 from independently certified prime-log intervals. Let m_i=floor(L_i/Q). Always

    Q(m_-+m_+) ≤ D(n) < Q(m_-+m_+) + 2(Q+1).

Now let

    e_- = min(5,max(0,m_-)),
    e_+ = min(0,max(−5,m_+)).

If the small rail negatively overflows (m_-<0), then e_-+e_+≤0. If the large rail negatively overflows (m_+<−5), the sum is again ≤0. In the absence of either negative overflow, only downward clamping can occur, so a strictly positive e_-+e_+ certifies D(n)>0. Positive overflow is harmless for this implication. Under RH the centered bounds imply that eventually m_-∈[0,5] and m_+∈[−5,0]; in fact 13·0.42<6 and 13·0.04<1 leave room for the asymptotically negligible floor error. Hence there is eventually no clamping under RH, and 2/13<0.16 gives strict positivity. Conversely eventual success along prime n forces the half-prime sign and hence RH by the archived theorem.

## The physical count

Each absolute score is in {0,1,2,3,4,5}, so is the sum of two products of numbers in {0,1,2}; e.g. 5=2·2+1·1 and 3=2·1+1·1. Use two fixed core pairs per rail, one spare, and two pairs of ports in each of the A and B banks from the [shared-port lemma](https://github.com/eliottcassidy2000/math/blob/9d19491e4684be7caa10a00b47b3ca9b73979e48/research/rh-unweighted-tournament-two-triangle-counts.md). This gives 4+4+1+4+4=17 vertices. The difference of the two total unmarked cyclic triangle counts is exactly 4(e_-+e_+). The graph build makes only local bounded-score decisions after the independent prime streams; it never forms their signed sum.

The fixed range does not contradict the cubic capacity lower bound in the arbitrary exact-block model. Neither rail promises to recover every rounded integer. It instead guarantees a safe comparison and promises completeness only in the RH case.
