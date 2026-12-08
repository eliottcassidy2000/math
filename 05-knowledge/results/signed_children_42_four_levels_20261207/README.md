# Four exact signed levels on the 42-clock

Follow-up to [the single-contact chart and its intercept-37 obstruction](https://github.com/eliottcassidy2000/math/blob/a75c1486f37c9cc04a0f5253713e258b064a67b7/05-knowledge/results/signed_children_14_42_poset_20261207/README.md) and [the Conway refinement and cut-poset comparison](../conway_refinement_chanpak_cut_poset_20261207/README.md).

**Theorem.** For every integer k≥1, every vertex down to depth four of the numerical signed-doubling tree rooted at h=9+21·2^k is the Hamiltonian path count of an explicit tournament. The tree has 31 heights, including the root. For k≥3 the same terminal and at least k−2 old spacers can be kept throughout; the remainder at each node is a core of at most 12 vertices. Keeping these vertices does not impose monotonicity on the intermediate heights during a core replacement, or assert that a single vertex insertion suffices.

## The refined terminal interface

Put core C, s≥1 transitive spacers, and terminal z in dominance order; reverse exactly the arcs z–r for r in a marked set M⊆C. Let H count Hamilton paths, with H(empty)=1. Let R_r count ordered two-path partitions into a possibly empty prefix and a nonempty suffix starting at r. Let B_ij count the partitions with nonempty prefix ending at i and suffix starting at j. Define R(M)=Σ(R_r : r∈M) and D(M)=Σ(B_ij : i,j∈M). Then the height is

    H(C) - D(M) + 2^s R(M).

If z is last the height contribution is H(C). Otherwise the vertex immediately following z must be in M. The order of old core vertices consists of two directed paths, the second nonempty, with a spacer subset immediately before z and its complement at the end. Among all choices for the spacer subset the only bad one is empty, when a nonempty prefix ends at a mark (then its last vertex cannot enter z). The correction counts precisely this case. With one mark D=0. For distinct i,j, the exact second difference from adding marks i and j is -(B_ij+B_ji), independent of s and of the other marks. The leading coefficient adds under mark union; the intercept has a concrete pair interaction.

The 57-path seven-vertex core with outgoing row masks [62,124,24,48,96,68,13] and marks 2,6 has R_2=83, R_6=85, D=20. The profile becomes (37,168) rather than (57,168). Hence it covers the previously missing 37+21·2^(k+2) for k≥2. The k=1 height 205 has a direct checked witness.

## Ordered-join composition

For a marked core also record L (the converse response), S and E (numbers of Hamilton paths starting and ending in the marked set), and U=H+Σ_r R_r with the latter sum over all vertices. If the core is an ordered join X→Y and it carries marks in both pieces, split the two paths of a partition at the dominance cut. This gives

    H = H_X H_Y
    R = R_X U_Y + H_X R_Y
    D = H_Y D_X + H_X D_Y + E_X S_Y + R_X L_Y.

For the cross term with marked prefix end in X and marked suffix start in Y, each path uses exactly its own block, giving E_X S_Y. For the opposite assignment the two paths split independently in the two blocks, giving R_X L_Y. Simultaneous forward and backward interface data, rather than H alone, make this compositional. In particular, appending an unmarked block Y multiplies the intercept by H_Y and the slope by U_Y. These can differ: the unmarked block [8,1,3,6] has (H,U)=(5,32), so it sends any profile (A,B) to (5A,32B). The intercept scales by five, whereas the continuation simply moves five steps along the binary clock.

## What the signed tree now certifies

The map is h→2h±1. At depth d its descendants have the common term 21·2^(k+d), plus every odd intercept from 8·2^d+1 through 10·2^d−1, by induction on d. For each such intercept a the replay supplies an exact (a,21·2^j) profile and uses s=k+d−j spacers. If s<1 it instead supplies a direct small-k witness. At depth four there are 16 profiles, including (143,168) and (155,1344). Every profile has j≤d+2. For k≥3 keep k−2 spacers at the end of the spacer chain; the surplus integral number d+2−j is bounded and can be regarded as part of the changing core. The maximum core size is 12.

[Replay](verify.cjs): run `node verify.cjs`. It checks 31 core profiles and 14 direct exceptions. Forward/backward subset DP computes the responses, and counting paths anew on the expanded tournament checks each core at three positive spacer counts (or uses the finite witness where unavailable). The algebraic identity, not runtime sampling, handles all k. The bare searches for witnesses used deterministic seeded tournament sampling and targeted local flips; the checked row masks make rerunning discovery unnecessary.

This is a four-level closure theorem on an infinite ray, not closure of all admissible heights. To extend it indefinitely while keeping this exact spacer ansatz, the core size must be allowed to grow. Indeed A=H(C)-D(M)≤H(C)≤n! on n core vertices, while the depth-d intercepts exceed 8·2^d. Thus n log₂ n≥d+3. A finite table of bounded cores alone cannot be an arbitrary-depth proof.
