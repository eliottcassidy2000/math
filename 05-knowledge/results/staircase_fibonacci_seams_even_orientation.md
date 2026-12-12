# Even and odd matchings in the diagonal-erased Fibonacci seam

This joins [the exact diagonal-erasure decoder](https://github.com/eliottcassidy2000/math/commit/8f84cbffa08459988a7b0f1e3b010b2307dac20c) to [the even-matching seam question](https://github.com/eliottcassidy2000/abstract-structures/commit/2e6d8c356684462d147ac4e6da1083e6b556fe4b). Keep the outer ports marked. The observable is the off-diagonal integer entries of UPU, with U the strict upper triangular all-ones board and P a permutation. The result describes the *individual* legal matchings, not the lattice they span.

**Exact fiber parity.** Each nonempty fiber is a product of path-matching choices, with fixed forced assignments. In each path block a dimer is an adjacent swap, so the difference between even and odd counts in any fiber is 0 or ±1. If m≥3, the largest even fiber and the largest odd fiber are both realized by the largest unrestricted fiber, with exact sizes

    (F_m + (-1)^(m−1) J_(m−1))/2  [even],
    (F_m − (-1)^(m−1) J_(m−1))/2  [odd],

where J_0=J_1=1, J_j=J_(j−1)−J_(j−2). Thus J is the six-phase sequence 1,1,0,−1,−1,0 repeated. At widths one and two all fibers have size one; the odd class is absent at width one.

Proof. Apply the earlier decoder to the tridiagonal bipartite band after removing all fixed outside-band entries. Let r and c be the least remaining row and column indices in the band coordinates. If unequal, the allowed distance-one condition either forces the leading pair or proves no matching. If equal, take the maximal consecutive run starting there whose indices occur on *both* sides. At the first common index a matching is either straight or paired crossed with the next common index; the crossed pair is forced if the straight choice is not taken. This exhausts the possibilities because a displacement greater than one has no edge, and both smaller indices have already been removed. Repeating through the run proves it contributes an independent path matching. At the terminal index a crossed pair is unavailable since the next index is not common. The same row and column sets remain after the whole run, independent of its tiling. This yields the claimed product across runs and all intervening forced assignments.

Fix the all-straight choice in each run as reference. Each dimer transposes two assignments and changes the sign once. For a run of length j, the signed count obeys J_j=J_(j−1)−J_(j−2): a leading monomer leaves the sign and a leading dimer reverses it. The product of these signed counts, times the forced reference sign, is the whole fiber's even-minus-odd count. The six phases are immediate from the recurrence.

The unrestricted maximum F_m has P_(1,m)=1 and one free run of length m−1. The all-straight permutation on that band sends row i>1 to column i−1, with row one to m, so has sign (-1)^(m−1). Any other fiber has at most m−2 rows left in the band: leaving m−1 requires the excluded row and column to be matched directly to each other. Thus any other fiber has total at most F_(m−1)<F_m. Since every fiber is parity-balanced up to one, no smaller fiber can beat even the minority count of this maximum one (ceil((F_m−1)/2)≤floor(F_m/2)). This proves the two exact maxima.

The guarded Zeckendorf word in the unrestricted decoder therefore has a second independent readout: parity equals dimer-popcount modulo two, with a known reference sign. This is distinct from the higher-depth embedded-row-lattice test, and does not make odd physical frame changes legal.
