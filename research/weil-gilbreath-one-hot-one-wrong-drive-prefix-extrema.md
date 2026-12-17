# One wrong binary drive report: exact cooling by lane-prefix extrema

The [arbitrary known-drive fold](https://github.com/eliottcassidy2000/abstract-structures/blob/6bb58a082680be49e0cea393344ef6455c0a718c/abstract-concepts/pascal-coset-weighted-fold-and-cooling.md) prices a one-hot register when all predecessors start binary. The [robust lane dynamic program](https://github.com/eliottcassidy2000/math/blob/6c9659aa0bba242152e3366fd0c9020376b546c8/research/gilbreath-dyadic-hot-register-robust-drive-pulse-audit.md) tolerates any fixed number of incorrect drive reports when the number of binary predecessors is dyadic. At **one** wrong report there is an exact prefix-extrema formula, so each lane needs only its current imbalance and two extrema. This section treats a bit reported incorrectly about an actually binary drive, not an integer drive that may exceed one.

## Formula

Let k be a power of two, counting the binary predecessors between the actual base drive and the hot register. Their output y obeys Δ^k y=b, on indices ≥k, with arbitrary seed y_0,…,y_(k−1). In each residue lane mod k, start the output at zero and XOR the reported drive bits at subsequent lane sites. Let A_j denote the total signed imbalance of the resulting lane j, namely the sum of (−1)^y. Let m_j,M_j be the smallest and largest signed prefix sums before a potentially corrupt site (include the two end values 0 and A_j, which represent no effective change). Then the exact robust trough for total observed drive length L is

    clean = (L−Σ_j |A_j|)/2,
    worst loss = (1/2) max_j (max(|2m_j−A_j|, |2M_j−A_j|)−|A_j|),
    one-wrong minimum = clean − worst loss.

Indeed Δ^k=1+shift^k, so a wrong bit toggles a suffix of exactly one lane. A suffix toggle after a prefix of signed sum P changes the lane imbalance to 2P−A_j. The free seed allows a global complement in each lane. Its adversarial lowest pulse count is therefore the smaller of the two complementary weights. Maximize the absolute imbalance over all toggles: the extreme prefix sums suffice by convexity, and all their costs are attainable. Nonnegative local height gives an exact stop rule: the hot value loses one per genuine pulse while above one, and never becomes nonbinary again.

For a fixed horizon this is a single pass. For all horizons, only the updated lane's endpoint and extrema change at each site; the current largest loss can be maintained in a priority tree in O(log(k+1)) per site, or by scanning k lane losses. The first k input reports are outside the constrained recurrence and cannot harm this certificate. Exhaustive checks of every bit word through length ten with k∈{1,2,4,8}≤L, all seeds and all allowed fault positions, gave 7,914 agreements.

## Genuine one-hot windows

The transfer uses **depth along a right edge** as time, not the prime index. Let e_n(d) be the integer half-gap right edge at prime p_n, with top entry (p_n−p_(n−1))/2 and the prime-2 wall excluded. Set b_j(t)=e_(m+j)(t+j) on a bundle of successive edges starting at edge m. The exact recurrence is b_j(t)=|b_j(t−1)−b_(j−1)(t)|. At a seam t₀, suppose b₀ is already binary thereafter (in the retained old tail), b₁,…,b_k are binary at t₀, and b_(k+1)(t₀)=H>1. Then the model applies with drive b₀ at t₀+1,t₀+2,… . Choosing free seeds can only weaken the bound on the actual known predecessor state; the true state is included.

Sieve actual primes through 100,000. For each final edge n≥15 (zero-based indexing starting at prime 2) and each k=1,…,12, take m=n−k−1. Scan seam t₀ beginning at the first depth of the longest binary suffix of e_m and ending where the final hot value is still possible. Keep every seam satisfying the three displayed integer conditions. The clean arbitrary-drive fold certified cooling within the available binary drive at **all 12,806** eligible seams. For k=1,2,4,8 the one-fault formula certified it at all **7,648** eligible seams as well:

    k    eligible    latest clean bound    latest one-fault bound
    1       3565               56                      57
    2       2388               50                      58
    4       1221               52                      56
    8        474               42                      48

A reproducible example: use the bundle ending at primes 31,391, 31,393, 31,397, 31,469. At aligned seam depth 11, the two intervening registers are 0,1 and the last is 20. The actual last register cools 33 sites later. Without knowing the two seeds, the clean certificate takes 47; tolerating one wrong binary drive report takes 58. The first 58 actual drive bits are

    0110100100111000011110110010010100101101000111001101010010

Checking all four seeds and each error position directly gives 18 required cooling pulses in the first 57 sites in the worst case, and 19 in the first 58 (the target is 19). The largest one-fault surcharge observed in the full test was 13 sites, not a universal bound.

To replay, start with e at prime 5 equal to [1]; prepend the next half-gap and append abs(last−old entry) while scanning the preceding edge. For each eligible seam stop at the end of the base edge. For general k compute a particular pulse word by setting the first k drive positions to zero, then applying inclusive prefix XOR along strides 2^j for the set bits of k. Add all freely seeded Pascal words by the [half-size cost decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/21d1744c51cf03752dc72097ac38f5148d25dbb9/abstract-concepts/gilbreath-binary-aftershock-cap-one-pascal-decoder.md), giving the clean minimum. For dyadic k use the above prefix extrema for the one-fault test instead.

The [disjoint-triangle phase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) motivates fixing the spatial seam before counting hits; the [marked periodic syndrome](https://github.com/eliottcassidy2000/math/blob/4b7650bfa11d67a6aa64065a4c0fe6b6a62e0c3b/research/weil-gilbreath-periodic-syndrome-tail-reserve.md) gives free lane complements; the [wheel burst effect](https://github.com/eliottcassidy2000/abstract-structures/blob/25be1ca6a51282f425686b441dde4c9a5bb5c034/abstract-concepts/alternating-half-gap-exact-burst-tariffs.md) also separates a local report error from the long resulting phase reversal, but for another observer. These tests start where the necessary integer seam is already certified. They do not establish that such seams always occur, that all registers are controlled by one-hot states, or any uniform upper bound on actual prime gaps.
