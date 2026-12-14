# A uniform low digit gives path-wire hardness with k+1 sizes

[Gauss’s path-wire reduction](https://github.com/eliottcassidy2000/math/blob/651ef01451df725aef7bf8b2bf272d2a7afe6406/research/erdos600_exact_score_connected_degree_four_path_wires_20261214.md) gives connected outerplanar cap-one bases of maximum degree four, eligible paths, and k+3 distinct original fiber sizes for multicolored k-Clique. The same restrictions need only **k+1 sizes** (or d+1 for d carry-free bundles). Two changes suffice: put all movable weights at 1 modulo the radix so both endpoints can receive symmetric light triangles, and let path lengths carry the padding that otherwise requires a separate alphabet value.

## The low digit has no refunded domain wall

Start from d nonnegative-coefficient logical equations Σ_j a_ij σ_j=T_i in binary signs σ_j∈{−1,+1}, using one packed row per color as in the prior clique construction. Their solutions have known sign total Q. For instance convert the clique's deficits to (1−σ_j)/2 and multiply each equation by two. Double all coefficients and targets once more if necessary so Σ_i T_i is even.

Use only sizes 1 and 1+B^i (1≤i≤d), for a radix B chosen below. For candidate j make a movable path with a_ij interior vertices of tag i, and two additional endpoints of tag d. Its length in vertices is L_j=2+Σ_i a_ij. Every path edge has a private size-one page, and **at both endpoints** attach one extra triangle on two private size-one vertices. An interior mover has two movable neighbors and two light pages. An endpoint mover has one movable neighbor, one old page and two added light neighbors. Consequently every movable degree has low digit exactly four, independently of tags. The low linear score is zero by global balance. The low remainder of the gain is simply Σ_edges y_u y_v over the eligible paths.

Prescribe its maximum E, the number of eligible edges. With B larger than 2E, equality in this digit forces the literal maximum, with every edge product equal to +1. Since each path has at least two vertices, all its signs are uniformly +1 or uniformly −1. No domain-wall guard digit is needed. The key difference from using movable sizes divisible by B is the common +1, which makes the interior and the two separately corrected ends agree modulo B.

## Recover the last row from balance instead of a filler size

Write L_i(σ)=Σ_j a_ij σ_j and D=Σ_i L_i(σ); let S=Σ_j σ_j be the candidate sign sum. A data vertex with tag i contributes its two neighboring signs to digit i. The two tag-d endpoints of each candidate path contribute one each, giving the extra top term 2S.

Add f filler paths of length two, each of whose endpoints also has tag d and the same private light triangles. Put F for their eventual sign sum. Their top-digit contribution and their contribution to balance are both 2F. Thus for any uniform path assignment the high digit equations and actual balance read

    digit i<d = 2 L_i(σ),
    digit d   = 2 ( L_d(σ)+S+F ),
    balance   = D+2S+2F.

Put Tsum=Σ_i T_i and F₀=−Q−Tsum/2. Use exactly f=|F₀| filler paths. Target lower high digits 2T_i and top digit 2(T_d+Q+F₀)=2T_d−Tsum. Choose B large enough that **all** digit discrepancies have magnitude below B even for nonuniform choices (the absolute top read is bounded by twice the number of movers, and all targets are known). Equality of exact scores then checks the signed digits successively, with no carry.

After the low check has forced uniform signs, summing high digit equations gives 2(D+S+F)=Tsum, while balance gives D+2(S+F)=0. Subtract to obtain D=Tsum. Since every lower row agrees with its target, the last row does as well. Thus S=Q, and balance now fixes F=F₀. Exactly |F₀| fillers make this a saturated sign sum, so all fillers are uniquely forced (and no fillers are required if F₀=0). Conversely a clique gives its unique candidate signs and the forced filler signs, satisfying every digit and balance. This is parsimonious.

The sizes are one light value and d data values, with no separate filler or guard size. Path and filler lengths are polynomial in the explicit packed coefficients for fixed-size bundles. As in the prior wire construction, connect decorated paths in a chain by one triangle on two distinct old light pages and a new light vertex per join, using different old pages for the two joins at interior pieces. Every eligible vertex and its weighted degree are unaffected, each old page used for a join rises only from degree two to degree four, and the union is an outerplanar cactus. All base edges keep exactly one triangle. The physical unit resize is legal at the adjacent cap.

This proves W[1]-hardness of a remote exact score in the distinct-size parameter even on connected outerplanar cap-one bases of maximum degree four, with eligible graph a path forest and at most k+1 sizes. It complements the [k-size star construction](https://github.com/eliottcassidy2000/math/blob/7039b86afdf0d62f218f859f4cc7305c4f51d580/research/erdos600_exact_score_clique_k_sizes_shared_top_moment_20261214.md), which neither bounds degree nor makes eligible components paths. No optimality of k+1 or unrestricted Erdős #600 claim is made.
