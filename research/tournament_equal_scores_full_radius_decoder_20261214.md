# Polynomial decoder at the full oriented-triangle noise radius

The [score-conditioned distance theorem](https://github.com/eliottcassidy2000/math/commit/83742b7ecd893db9da89e262ffa89ed720fa18c5) guarantees unique correction of s wrong and e erased oriented triangle reports for 2s+e<3n−8 at n≥18, provided labeled outdegrees are known exactly. The full radius has a direct polynomial-time decoder. It reconstructs the labeled tournament itself, and therefore any induced path statistic. It does not make evaluation of all those path counts polynomial-time.

Let S=A−Aᵀ, r_i=2d_i−(n−1), and write C_vij=S_vi+S_ij+S_jv. From the exact faces through a single apex v and known scores one obtains
    n S_vi = sum_j C_vij − r_i + r_v,
    S_ij = C_vij − S_vi + S_vj.
The omitted repeated-label faces are zero. Thus a proposed apex chart has at most one completion; just check for integral ±1 off-diagonal entries, antisymmetry and the prescribed scores.

For each vertex v, count its erased faces e_v. If e_v>8 it can be skipped. Enumerate every completion of its erased faces from {-3,-1,1,3}, and in its received faces replace values at up to floor((8−e_v)/2) positions. Reconstruct from every candidate chart and retain a valid tournament if its full deck disagrees with at most s nonerased replies. The global distance theorem ensures there can be only one such tournament. To see that one is found, let s_v be the true number of errors on the faces through v. Then
    sum_v (2s_v+e_v) = 3(2s+e) ≤ 9n−27.
Some apex has 2s_v+e_v≤8, so the local enumeration at that apex includes the exact chart. There are O(n^8) charts per apex (at most four changed positions from O(n²) faces, and a constant number of value assignments) and O(n³) tests per chart. Thus a direct implementation runs in O(n^12), without any heuristic recoverability assumption.

This is the constructive use of the same low-defect apex that appears in the distance proof. It differs from the [score-free tetrahedral majority vote](https://github.com/eliottcassidy2000/abstract-structures/commit/329a5fb3f6956fec20bd5273c3aa2886a5e98cda), which can tolerate only the smaller worst-case radius. At the sharp threshold, the regular carousel triangle-reversal pair already disagrees on an induced path count, so no algorithm, even one targeting only paths, uniformly improves the bound for that stratum.
