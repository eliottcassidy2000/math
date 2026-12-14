# Mixed base-eight orders: sharp criterion for interval filling

Combine the [exact difference carries](https://github.com/eliottcassidy2000/math/commit/15ff9b0cb6d074d646d030affe77fcfda054dd5d) with the third order (2s,2s,3s), whose inverse offset digits are ±7. Choose any of the six-, four-, or two-branch orders independently at each scale. The *reflected, normalized half-difference set* has positive Lebesgue measure **iff** the two-branch order is used only finitely often. In the finite case it is a finite union of nondegenerate intervals; in the infinite case it has measure zero and no interval.

For the two-branch order the half-difference digits are {−7,0,7}. The three surviving carry states from the first note have transition-count matrix [[2,1,0],[1,2,0],[1,1,2]]. This follows by the same check of d+c−z mod 8. Relative to eight standard-digit choices, each row loses at least half its mass: its row sum is ≤4. The other two orders have row sums ≤8. Thus among standard strings of length k the number that survive the carry tests is ≤8^k·2^(−b_k), where b_k is the number of two-branch scales in the prefix. This bound is independent of whether the signs/digits are read in reverse scale order, because every row bound multiplies. The number of reflected signed half-difference centers is at most twice that bound. The depth-k cylinders have length 2·8^(−k), because the remaining tail is bounded by one unit after rescaling; consequently total covering length is at most 4·2^(−b_k). If b_k→∞, measure is zero.

If only finitely many two-branch orders occur, the remaining two possible digit sets both have successive gaps at most two with extremes ±7. Their first-level translates of [-1,1] cover it in either order. Regardless of how the six- and four-branch scales alternate afterward, every point in [-1,1] can be greedily kept in a nested cylinder, so the tail is a full interval. The earlier finite prefix supplies finitely many affine images of that interval.

For exact finite counts one can compress the two single-carry states to their sum and track their difference separately. The difference count stays 1 for every order. The matrices on aggregated (single, double) counts, as row-vector transitions, are
    six  [[3,5],[0,8]],
    four [[5,2],[0,8]],
    two  [[3,0],[2,2]].
Starting at (1,0), the signed count at depth k is single+2·double. This reads the entire order itinerary at the level of exact counts without confusing limiting geometry with finite lattice saturation.
