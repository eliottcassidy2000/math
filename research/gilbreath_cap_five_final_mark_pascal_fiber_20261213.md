# A final wall mark at cap five: a Pascal-sized middle fiber

Start with the [sharp cap-three final-mark fiber](https://github.com/eliottcassidy2000/abstract-structures/blob/b4427acff5cafaa3c53711237a9349e2c641b093/abstract-concepts/gilbreath-cap-three-wall-fiber-one-mark-collapse.md), [cap-free parity runs](https://github.com/eliottcassidy2000/abstract-structures/commit/5cd87861464370f9d88519b4db653223de8ce186), and the [perpendicular inverse comparison marks](https://github.com/eliottcassidy2000/abstract-structures/blob/c8cc5ad6c262eff6e60428c41b7d0e72a35e2fc4/abstract-concepts/perpendicular-gilbreath-staircase-inverse-branch-charges.md). Here the data are bounded nonnegative integers, not consecutive prime gaps.

Fix a top prefix of length m+2 with wall equal to 1 through age m and with a specified even final height at age m+1. At cap five, let F_e(m) count the prefixes for final height e. For 0≤h<m, define J_h={i<m : i contains all 1 bits of h}. Put l_h=max J_h and Z_h=l_h−h+1−|J_h|. Then exactly

    F_4(m)=1,
    F_2(m)=1+Σ_(0≤h<m) 2^Z_h,
    F_0(m)=3(3^m+1)/2−F_2(m)−1.

For example m=8 gives 9,815, 27 and 1 prefixes ending at 0, 2 and 4 respectively. All three wall words have the same complete parity word.

## Even prefix and odd traveler

Pascal inversion over F₂ fixes the top parity to odd, m evens, odd. Write the row as (1, 2b₁,…,2b_m, u) with b_i in {0,1,2} and u in {1,3,5}. The warmup is safe exactly when the left wall of b is binary: at each warmup step the comparison is |1−2b'|, which is 1 exactly for b'∈{0,1}.

For an input capped at two, its whole left wall is binary iff the top is all zeros or all entries before the first 1 are zero. If there is a preceding 2, the first such 2 crosses an all-zero prefix and appears at the wall at its exact age. Conversely all-zero predecessors give a binary start. Once an odd wall height occurs, it is 1. Any subsequent wall-zero parity block starts from an odd prefix in the preceding row, because a consecutive string of parity-zero differences has equal parents starting from that leading odd. Every such parent is literally 1 under cap two, so the zero block has no excess. This proves the criterion and gives exactly (3^m+1)/2 admissible b, each allowing three u values.

Let v be the right wall of the b-triangle, recorded from age zero to m−1. From right to left along the exposed odd lineage, the odd value is updated by u→|u−2v|. Its last value is compared with the warmup wall's 1, and gives terminal mark u−1. A v=0 preserves u. A v=1 sends 5 to 3, and 1 or 3 to 1. A v=2 sends 5 to 1 and exchanges 1 and 3. After the *first* 1 on the right wall of b, no further 2 appears there: the preceding cap-two zero-block argument applies also to the reversed row. These are actual integer transitions; collapsing either of the odd marks modulo two would miss the difference.

Final mark 4 requires that u began at 5 and that all v were zero; that forces b=0, since the first nonzero entry of a word with a preceding zero stretch is exposed at its exact age. Final mark 2 when b=0 comes only from u=3. For b≠0 admissibility forces at least one 1 somewhere in b, hence at least one 1 on its right parity wall (the finite Pascal map is invertible). To end at u=3, it must start at 5, see no 2 before the first 1, and see exactly one 1 in the whole sequence v; otherwise after that first 1 it eventually drops to 1 without any further 2 available to raise it. This is precisely the condition: right wall v has a single 1, at age h, and every other entry is zero.

Reverse b and invert that single parity pulse. Its odd top positions are exactly J_h, so those entries are forced to be 1. Its top positions before h must all be zero to avoid an early 2 on the right wall, and after l_h they must all be zero for admissibility from the left. Each of the Z_h even positions between h and l_h can be 0 or 2 independently. This accounts for the sum and the total-count subtraction gives F_0.

## A dyadic middle-fiber law

If m=2^d, then l_h=m−1 and |J_h|=2^(d−popcount(h)). The exponent in the h term is m−h−2^(d−popcount(h)). At fixed popcount t the largest exponent uses the smallest h, namely 2^t−1. The optimization in t is therefore exactly the minimum of 2^t+2^(d−t)−1, attained by balancing the two bit counts. Put c_d=2^floor(d/2)+2^ceil(d/2)−1. The largest term is 2^(m−c_d), so

    2^(m−c_d) ≤ F_2(m) ≤ 1+m·2^(m−c_d).

This middle fiber is exponential but loses Θ(sqrt(m)) bits relative to 2^m. It is also exponentially smaller than the terminal-zero fiber on the 3^m scale. This is a precise separation between a parity match and a usable integer color, not a frequency model for primes.

More generally, for an all-one warmup followed by a positive even mark 2a, any height cap must be at least 2a+1 (the last right parent must be that odd height). At this minimal cap, the unique prefix is (1,0,…,0,2a+1). To preserve the maximum along the odd lineage requires every even sibling to be zero, which forces the all-zero intermediate base as above. Cap five is the first odd cap where a strictly lower positive even mark can have the above large middle fiber.

Replay: exhaust the 3·3^m parity-compatible inputs for each m from 0 through 8, checking the complete warmup and final height directly by absolute differences. All 29,523 inputs give the displayed counts. The dyadic calculation uses exact binomial parity and a separate integer minimization.
