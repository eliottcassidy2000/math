# Straight-rail footprint additivity for exponentially many tolls

The [multi-toll leading-mass construction](https://github.com/eliottcassidy2000/math/blob/f4f136ff0ce879e9200da6ee4bf925f4b3736188/research/gilbreath-straight-rail-several-tolls-sharp-leading-mass.md) treats fixed s or log(s)=o(sqrt(m)) tolls at width 2^m. The same sharp constant holds **uniformly for 1≤s≤2^(m/36)**:
    max odd mass = (3/7+o(1)) s 3^m.
This is still a model in the rail's own sibling triangle, not a realization by actual primes.

Use the [paired-bit characterization of single-toll maximizers](https://github.com/eliottcassidy2000/math/blob/8efbd0b0cdb15ce0c640b952ea9ad5cd33798ef3/research/weil-gilbreath-straight-rail-sharp-single-toll-footprint.md). Choosing each disjoint bit pair to be 01 or 10 gives at least 2^floor(m/2) maximizing addresses. Pack a subset of those addresses by greedily removing every other address whose difference from the chosen address has fewer than floor(m/20) disjoint adjacent mixed bit pairs.

The number of bad differences is at most
    2 sum_(0≤j≤m/10) binom(m−1,j) = 2^(H_2(1/10)m+o(m)).
Indeed, consider the edges of the path of bit positions at which the bit changes. A maximum matching among these edges contains at least half of them. So a bad difference has fewer than m/10 transitions, and choosing the first bit and transition locations specifies it. For any fixed address there are at most twice as many other addresses removed (one on either side per difference). The greedy packing therefore provides
    2^((1/2−H_2(1/10))m−o(m))
addresses, where 1/2−H_2(1/10)>0.031. This exceeds 2^(m/36) for large m.

The [four-state carry bound](https://github.com/eliottcassidy2000/math/blob/f4f136ff0ce879e9200da6ee4bf925f4b3736188/research/gilbreath-straight-rail-several-tolls-sharp-leading-mass.md) gives overlap at most 3^m(2/3)^floor(m/20) between any two selected toll footprints. Take any s packed addresses. The XOR mass loses at most twice the sum of the pair overlaps compared to the sum of the individual footprint masses. Relative to s3^m the loss is at most (s−1)(2/3)^floor(m/20), exponentially small because log₂(3/2)/20 > 1/36. The individual masses supply the upper bound and tend to (3/7)3^m, proving the assertion.

More generally any exponent strictly below min(1/2−H_2(2δ), δ log₂(3/2)) works with bad differences defined by δm disjoint mixed pairs, for any 0<δ<1/4 for which the minimum is positive. The gain over the periodic construction is that it suffices to count all low-transition differences, not to enforce a common short period. The argument does not give a quadratic collar mass on an actual-prime route or charge across turns.
