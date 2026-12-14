# Maximum balanced unit gain is NP-complete, even with equal weighted degrees

[Euler’s two-or-four-site criterion](https://github.com/eliottcassidy2000/each-problem/blob/ee33f4c19f93bb9823e2614b9056aaaa2d0b140e/erdos-600/unit-fiber-actual-gain-two-or-four-site-certificate.md) decides whether a lift admits **any** positive unit resizing. Finding the **maximum** gain is NP-complete in the threshold formulation. This holds with original fiber sizes only 1 and 3, eligible fibers precisely the size-3 ones, and identical old weighted degrees on all eligible vertices. Thus the hardness is genuinely quadratic and does not arise from distinct linear scores or from the [unrestricted one-center spoke problem](https://github.com/eliottcassidy2000/math/blob/645dcf8c83702410eccc262a4d29489b29e89168/research/erdos600_unmarked_single_center_cap_two_insertion_np_complete_20261214.md).

## Encode a bisection by unanimous triangle fans

Take an arbitrary simple graph R on an even number n of vertices with m edges. Write L=m+1. For every vertex of R create a block: a center and L private triangles meeting only at this center, with two distinct wing vertices per triangle. Every block vertex is eligible and starts with fiber size 3. Choose a different wing triangle for each incidence of an R-edge at that block, and choose one of its wings to be the port. For each edge of R, join its two designated ports and complete that edge with a unique new witness, whose fiber has size 1. These interblock port edges form a matching on the vertices of the base. All graph edges so far have exactly one triangular page: a triangle made of just block vertices cannot use the matching to cross between blocks.

Old weighted degrees of eligible vertices are even: a center has 6L, a plain wing has 6, and a port has 10. Equalize them to any common even degree D≥max(6L,10) by attaching private triangles at eligible vertices, each with two new size-one vertices. A private triangle adds two to the weighted degree and does not introduce another page on existing edges. It also does not add an eligible vertex. The resulting marked base is cap one, with polynomially many vertices. For a balanced resizing x∈{−1,0,1} on the eligible vertices the linear contribution is DΣx=0, and shrinking by at most one never empties a fiber. Every resulting edge therefore has between one and four pages.

If every block takes a unanimous sign σ∈{−1,1}, balance is exactly the bisection constraint on R. The objective is then

    3Ln + m − 2·cut_R(σ).

We prove an optimum can be made unanimous on every block, with balanced block signs; thus the exact maximum equals 3Ln+m−2·minimum_bisection(R).

## No zero center or net block imbalance can win

A balanced unanimous configuration exists and has gain at least 3Ln−m. If any center has sign zero, its L wing triangles have quadratic gain at most L in total, rather than 3L. Other block triangles contribute at most three apiece, and the port matching contributes at most m. Since 2L>2m, such a configuration cannot be optimal.

For a nonzero center σ, a wing triangle whose other two signs are x,y loses

    3−σx−σy−xy ≥ |x−σ|+|y−σ|

relative to making that triangle unanimous. The inequality uses |x−σ|=1−σx and xy≤1. If all centers are nonzero but not balanced as block signs, making all blocks unanimous has total sign of magnitude at least 2(2L+1), since n is even. The original signs were balanced, so wing deviations from their centers have absolute sum at least 2(2L+1). This forces internal loss more than 2m; the port matching cannot offset it. Hence the center signs of any optimum already balance.

Now round each wing to its existing center sign. This preserves total balance since the block signs balance. The total internal improvement is at least the sum of absolute changes on the wings. On a port edge, the possible loss from rounding is at most the sum of the absolute changes at its two endpoints, by |xy−x'y'|≤|x−x'|+|y−y'| on [−1,1]. Since distinct port edges have distinct endpoints, the total lost port gain is at most the same absolute-change budget. Thus rounding cannot decrease gain, proving the exact formula.

For NP-hardness of minimum bisection, add r isolated vertices to any r-vertex Max Cut input. Its maximum bisection on 2r vertices equals the original maximum cut, since either original side can be padded with isolates to size r. Take the complement; its minimum crossing count over bisections is r² minus that maximum. The displayed construction is polynomial in the resulting bisection instance. Checking the value of a proposed balanced resizing is polynomial, so the threshold problem is NP-complete.

## Three archive reads

- [Signed pairwise lonely-runner cut](https://github.com/eliottcassidy2000/math/blob/a61759e37823187acccf640f7f9812125c9dca90/01-canon/theorems/THM-426-signed-pairwise-gap-is-a-cut-of-Kn.md): a sign can be invisible to one observable while visible in its pair data. Here equal weighted degrees kill the one-site observable, leaving an exact cut objective.
- [Pascal gap-scale placement](https://github.com/eliottcassidy2000/math/blob/a61759e37823187acccf640f7f9812125c9dca90/05-knowledge/results/shannon_pascal_gap_scale_placement_balanced_obstruction_20261212.md): marked cuts control which pairs are separated. Here order-preserving balance is a global constraint on sign blocks, not just independent local resizing.
- [Paley Latin row trades](https://github.com/eliottcassidy2000/math/blob/a61759e37823187acccf640f7f9812125c9dca90/05-knowledge/results/paley_cross_orbit_latin_row_trades_20261211.md): keep the third role even when pair traces repeat. Here the unique light witness on a port edge makes the cut instance legal without adding another variable.

This does not imply hardness of the unrestricted Erdős #600 gap, or that exact optimization on its actual extremizers has this complexity.
