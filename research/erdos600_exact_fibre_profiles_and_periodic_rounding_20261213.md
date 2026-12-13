# Exact finite fibre profiles and periodic rounding along every rational ray

The [profile polytope](https://github.com/eliottcassidy2000/abstract-structures/blob/b077cd3fb6794676ed1fcda62539037390ed7b23/abstract-concepts/thick-fibre-all-ratio-profile-polytope.md) gives the exact limiting score for fixed center size a and page cap K, up to constant rounding error. Refining its local view gives an exact finite-width test, and the rounding error along any rational shore ray is ultimately periodic. This concerns a single chart, not the allocation across an unrestricted Erdős #600 extremizer.

## Finite exact profiles

Label the center shore A. On the B side a profile retains its actual center set S⊂A and a vector d_T of contact counts, one entry for each possible *actual* C center set T. Allow a nonzero entry only when 1≤|S∩T|≤K. For each i in S require

    1 ≤ sum over T containing i of d_T ≤ K.

The empty S is isolated. The C profiles use the reflected rule. These lists are finite: summing the displayed incidence constraints bounds the complete contact degree by D=aK. Variables count vertices of each profile, and consume b and c slots. All edges between a particular type S and type T can now be built independently of those between any other pair. Their two specified degree lists are determined by the profile counts: a B profile with degree d_T contributes that degree to the S—T list, and similarly from C.

For each pair enforce simple bipartite graphicality, with zero degrees included. It is necessary and sufficient to equalize the degree sums and require for k≤D that the sum of the k largest left degrees is at most the sum over right vertices of min(k,degree). Here omit k if there are fewer than k left vertices. For k>D the inequality is automatic: the right side is the complete degree sum. This criterion follows by unit-capacity bipartite edges and the source/sink degree-capacity max-flow cut inequalities. Express each of the first D tests by finitely many linear implications: for every c_0,...,c_D summing to k, if there are at least c_j left vertices of degree j for each j, then the weighted sum Σj c_j is bounded by the indicated right sum. The number of implications is constant in the shore sizes. There is no asymptotic simplicity assumption.

Recover a simple chart by taking the separate realizing graphs, putting their vertices back at the same named profile positions, and adding the specified center spokes. A BC edge then has exactly |S∩T| pages; each spoke's page count was checked in the profile. Conversely any legal chart produces these data. Therefore attainable triples (b,c,edges) are exactly the integer solutions of a fixed finite Boolean combination of linear conditions after projection. This supplies an exact alternative to rounding a fractional block.

## Periodic correction without any length bound on the preperiod

Fix integer ray (b,c)=(u n,v n), and let λ be the limiting LP score per ray step. By the rational block construction in the profile-polytope proof, scale an optimal rational solution until it has a literal simple realization at some step n0 with exactly λ n0 edges. Pad with isolates if needed. Taking disjoint B,C sets and identifying corresponding named centers preserves all page counts: every triangle uses one B and one C from the same block. Thus F(n+n0)≥F(n)+λ n0 for the true integer optimum on the ray. The deficit λ n−F(n) is bounded below by zero and is nonincreasing along each congruence class modulo n0. Its increments on each class are integers because λ n0 is integral. It must stabilize in each class, proving eventual periodicity of the exact rounding correction. In particular a recurring exceptional residue is not evidence for an additional asymptotic face.

The finite exact profile test is sharper at small widths, and the block argument shows why its small-width losses can only persist periodically on a fixed rational ray.
