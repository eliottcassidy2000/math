# Every assignment on a perfect matching extends across the triangle dual

2026-12-12. Follow-up to Euclid's Golay torus count. Instead of summing over the deleted (matching) edges, prescribe every one of their colors first. There is still guaranteed room to repair every face, even with arbitrary seam flips.

Let D be a finite loopless cubic graph with a perfect matching M. Put a bit on each edge and allow each incidence its own fixed XOR offset. Require the three bits as read at a vertex to be not all equal. For each component cycle C of D−M let l be its length and let h be l plus the sum, modulo 2, of all incidence offsets on its cycle edges (not the matching edges). For every prescription of the M bits, the number of extensions is at least the product over C of 2 if h=0 and l if h=1. In a loopless graph l≥2. Parallel dual edges cause no problem.

## Proof and matrix dictionary

Once the matching bit at a vertex is fixed, the relation on incoming and outgoing cycle-edge stored bits forbids exactly one pair (a,b). The 2x2 Boolean relation, used now as an integer transfer matrix, contains precisely one permutation matrix P, with one extra entry. That permutation sends x to x XOR 1 XOR a XOR b, since the forbidden pair lies on the other permutation. Here a XOR b is the XOR of the two cycle-incidence offsets: the matching value cancels. Hence the product of the permutation matrices is the flip to power h, independently of the entire prescribed matching.

The conditional count on C is the trace of the transfer product. Gauge away the individual permutations by changing the intermediate bit bases, keeping their product on the wrap. Each local matrix is then I+E, where E is one off-diagonal matrix unit (upper or lower), with one fixed wrap flip to power h. If h=0, the empty term contributes 2. If h=1, each choice of exactly one E contributes 1, for l in total. Everything else is nonnegative. In fact this gives an exact count: every nonempty contribution is one alternating subsequence of the upper/lower units, of even length for h=0 and odd length for h=1. This distinguishes the matching-dependent data from the twist, which is matching-independent. Witnesses at the lower bound can be built directly by following the empty or single-exception choices.

## Golay's 23-site torus

Use Euclid's coordinates: A_x is joined to B_x, B_(x−4), and B_(x+1). Prescribe all 23 diagonal bits A_x B_x. The other edges are one cycle of length 46 since a two-step turn translates by 5 modulo 23. With Euclid's seam bits (u,v), the XOR of offsets along that cycle is u XOR v (the p edges contribute v and four copies of u, and the q edges contribute one copy of u). Therefore EVERY one of the 2^23 diagonal prescriptions has at least 46 completions for u≠v, and at least two for u=v.

In the ordinary untwisted case the lower bound strengthens to 531 for every prescription. Here the canonical permutations are all swaps, so the transported extra entry at a vertex is determined by its matching bit XOR its cycle-position parity (up to a common flip). Each matching edge joins opposite parities on the bipartite 46-cycle, hence supplies one upper and one lower extra. In the exact expansion, each choice of one upper and one lower contributes 1 regardless of their order. The empty word contributes two more: 2+23^2=531. This proof uses a genuine global edge coloring in the untwisted case, and counts locally transported colors in the other cases.

This is a precoloring extension result, not just a partition function. It does not apply directly to Darby's ordinal witness, whose actual edges can belong to arbitrarily many triangles. At the level of triangle patches, the useful gluing condition is: if all shared edges are among the marked matching positions in each separate patch, all assignments to those positions extend. General shared edges, or extra triangles spanning patches, require a different argument.

Source for the specific Golay chart: https://github.com/eliottcassidy2000/math/blob/08a5bd672d4bb70f80801656dc23ce8a1e7629b8/05-knowledge/results/euclid_golay23_torus_two_color_holonomy_and_4097_repairs_20261212.md
