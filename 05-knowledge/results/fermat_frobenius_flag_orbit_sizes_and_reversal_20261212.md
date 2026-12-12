# Frobenius flag repairs: exact orbit sizes, and the reversal quotient

Proved December 12, 2026, continuing the [flag matching dictionary](fermat_frobenius_geodesic_flag_orbits_and_faithful_asymptotics_20261212.md). The group in this note is the endpoint-fixing geometric change-of-basis GL, optionally followed by exchanging endpoints and reversing time. It is not the packet-permutation quotient, and this is not an elliptic Tate or absolute-shtuka theorem.

In a shortest repair interval let the paired endpoint spaces have dimension m after removing their common intersection. The two flags in one of those spaces are deletion annihilators E and additions F. A word (open for delete, close for add) together with the relative permutation π of the two flags gives an orbit. Closing j is paired to opener π(j), so we use a perfect matching of 2m ordered event times as the orbit label.

## Nesting, not merely the Dyck word, measures the labelled multiplicity

If K is the matching and nest(K) counts pairs of arcs with one strictly inside the other, the exact number of labelled paths in its orbit is

    [m]_p! p^nest(K).

Indeed choose the deletion flag E in [m]_p! ways, and fix its coordinate basis. In column j, the canonical flag vector can be chosen with highest available pivot at π(j), coefficient 1 there, and 0 at all previously used pivot rows. The free entries are the lower coordinates not used by earlier pivots: exactly the future pivot indices smaller than π(j). To justify the normalization, reduce in descending pivot order by the previous columns, which do not alter larger rows; the remaining pivot and free entries reconstruct the flag uniquely. The total free count is inv(π). An inversion means the earlier closer is paired to a later opener: the arc starting at the earlier opener must contain the other arc. Thus inv(π)=nest(K). Summing over one Dyck word at each close yields [h]_p, because choosing the opener's rank from 1 to h contributes 0 through h−1 possible new nestings. This proves the weighted path formula without replacing flags by unrelated local choices. For alternative matching statistics see [Kasraoui–Zeng](https://arxiv.org/abs/math/0601081).

The fully nested matching is the unique largest orbit (all m(m−1)/2 pairs nested). Under uniform sampling of the labelled paths at fixed p, the probability of this orbit is asymptotic to (1−1/p)^m, by the previous note's partition limit. This is exponentially small even though the *entire* mountain word has probability tending to the nonzero product ∏_{h≥1}(1−p^(−h)). Consequently the typical seam shape need not identify even the most frequent orbit.

## Reversing time while exchanging the endpoints

Choose dual bases of the two endpoint spaces and use their exchange isometry while reversing a path. A different choice is absorbed by the endpoint-fixing geometric group. In common adapted coordinates, the same paired axis is now deleted at the reflection of its old addition and added at the reflection of its old deletion. Thus the action on matching labels reflects all event times, i -> 2m+1-i, and preserves nesting and the faithful-interior test.

Let T_m=(2m−1)!!, and let H_m count matchings invariant under this reflection. There are m mirror pairs of positions. In an invariant matching, each mirror pair is either paired internally, or matched to another mirror pair in one of two reflection-invariant ways. Hence

    H_m = sum_{0≤k≤m/2} m! / ((m−2k)! k!),
    H_0=H_1=1, H_m=H_(m−1)+2(m−1)H_(m−2).

The number of geometric orbits modulo reversal is (T_m+H_m)/2.

For faithful interiors in the split case write P_m for the number of matchings with no proper closed prefix, and J_m for the invariant ones among them. Use ordinary series T(z), H(z), and P(z), J(z) with constant terms 1,1,0,0 respectively. Every matching uniquely splits into nonempty consecutive primitive blocks. A reflection-invariant matching is a sequence of freely chosen primitive blocks on its left mirrored on its right, with either no central block or one reflection-invariant primitive block. Consequently

    T(z)=1/(1−P(z)),
    H(z)=(1+J(z))/(1−P(z²)),
    J(z)=H(z)/T(z²)−1.

Thus the faithful reversal-orbit count is (P_m+J_m)/2. These are formal series, no convergence assumed. For m=1,2,3,4,5 the two orbit counts (total, faithful) are (1,1), (3,2), (11,8), (65,47), (513,389). In particular the four-triangle case m=2 still has just three geometric orbits after reversal; Erdős's 12 counts the much smaller permutation group on packet labels together with reversal. The two answers are compatible and show exactly which marking is forgotten.
