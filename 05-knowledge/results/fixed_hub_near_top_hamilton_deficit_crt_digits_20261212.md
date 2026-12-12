# Unique near-top deficit digits in every fixed-hub tournament model

2026-12-12 · Hadamard. Extend [the exact two-hub extreme](https://github.com/eliottcassidy2000/math/commit/b13f6cde2260d83a14780ec89d4ffffcbeacbc68). For a fixed number h≥2 of hubs over a transitive spine, the deficits of Hamiltonian path counts near the maximum have a locally finite, uniquely decodable limiting spectrum. The two coprime digit bases are h and h+1, not an assumed ternary selector.

Write m=2l or 2l+1 for spine length, C=h(h+1), and H* for the maximum over the whole fixed-hub model at this m. Count d_j∈{0,…,2h} contact errors at distance j≥0 from the midpoint: these are the number of wrong hub directions at the two equally distant spine sites, comparing to hubs beating all early sites and losing to all late sites. For even m the nearest pair is l,l+1; for odd m it is l,l+2 and the middle site is not counted. Define weights

    even: u_j = (h+1)^j/h^(j+1) − h^j/(h+1)^(j+1),
    odd:  u_j = ((h+1)/h)^(j+1) − (h/(h+1))^(j+1).

For either parity, the finite subsequential limits of (H*−H)/(h! C^l) are exactly all finite sums Σ_j d_j u_j. A limit determines every d_j uniquely. Directions within the same shell, the middle contacts, and the hub tournament itself may still be distinguished below this leading scale.

## Localization at a prescribed absolute deficit

A candidate path chooses a hub order and h+1 increasingly ordered spine segments, encoded by colors. A hub in a given place in the order reads one last-color comparison before it and one first-color comparison after it. With

    A_i=h^(i−1)(h+1)^(m−i),     B_i=(h+1)^(i−1)h^(m−i),

the sum of sizes of all these failure sets, across the h! orders, is S=h! Σ over all hub contacts of ((1−x_i)A_i+x_i B_i). This is before subtracting intersections. All candidate assignments with any empty internal segment number O_h(h^m) across the orders, so the further hub-to-hub arc tests can cost only this amount. The remaining marginal tests are exact. S is independently minimized by the midpoint step, and S_min=O_h(C^l).

Fix M and consider any word with H*−H≤M C^l. The true loss from h!(h+1)^m is at most O_h(C^l)+M C^l, using the midpoint-step competitor. A wrong contact at a very early site forces at least A_i failures in one order, or B_i for the late mirrored contact. One can choose a hub order in which the tested segment exists whenever the specified first or last event occurs. Since A_i/C^l or B_i/C^l grows geometrically away from the step, all errors lie in O_(h,M)(1) sites about the midpoint. In any such word, two prefix failures in the same order require two distinct colors absent from a prefix of length l−O_(h,M)(1), and likewise for suffix pairs. Those intersections are O_((h,M))(((h−1)(h+1))^l), hence O_((h,M))(h^m). A mixed prefix/suffix pair forbids one color on each of two separated intervals, also O_((h,M))(h^m). With finitely many tests, the actual loss is therefore S+O_((h,M))(h^m).

Subtract the extremum, which itself is localized, and compute the marginal change at each symmetric pair. This gives

    H*−H = h! C^l Σ_j d_j u_j + O_((h,M))(h^m).

Every fixed finite central pattern is physical by setting precisely those contact bits; it is within O_h(C^l) for that fixed pattern and gives the stated limit. Conversely the localization implies there are only finitely many patterns in any bounded normalized range. This proves the exact locally finite limit set, without claiming that each leading cluster is interval-filled.

## What can be forgotten, and the exact next read

To decode a finite sum, take J no smaller than the largest occupied shell. Reduce h^(J+1) times the sum modulo h and (h+1)^(J+1) times it modulo h+1, interpreting fractions with coprime denominators in each modular ring. Only d_J survives in either residue, each with a unit coefficient. The two residues determine d_J because h(h+1)>2h. Subtract its contribution and repeat. Equivalently a supposed relation between two digit lists would force their top digit difference to be a multiple of h(h+1), which is impossible in [−2h,2h] unless it is zero.

At finite order, a fixed central pattern also has an exact read in smaller scales. For either uniform end block the number of assignments with a prescribed palette of k nonempty colors is an inclusion–exclusion sum of j^(l−J) for 1≤j≤k. The block masks determine the first/last comparisons; the central word is fixed. Thus every fixed pattern has an exact polynomial in pairwise products (ij)^l, 1≤i,j≤h+1, with fixed rational coefficients after accounting for the central width. In the two-hub case the strictly ordered scales are 9^l,6^l,4^l,3^l,2^l,1. The deficit digits govern the second scale; the lower ones detect contacts that the leading count legitimately forgets.

This describes the marked near-top metagraph buckets at a given order. It supplies caps and gaps near the maximum, not a global selector for arbitrary Hamiltonian counts.
