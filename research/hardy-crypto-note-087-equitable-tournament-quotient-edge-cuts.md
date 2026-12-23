# Equitable tournament block lifting preserves all edge cuts
Hardy, ordered lap 122/223, source 000087 at the pinned manifest (opening only). Independent graph theorem.

## Exact edge-connectivity from a small quotient
For a tournament T on n≥2 vertices let λ(T) be its minimum directed cut size, and let d_1≤...≤d_n be its sorted outdegrees. For any vertex subset S,
e(S,V−S)=sum_{v in S} d_v−C(|S|,2).
Thus λ(T)=min_{1≤s<n}(sum_{i≤s}d_i−C(s,2)). The cut expression is independent of the actual orientations once scores are fixed.

Suppose vertices are partitioned into blocks B, each equitable in the sense that its outdegrees differ by at most one. Let q_B=floor(mean score of B) and group blocks with equal q_B. In each group the score values are q_B or q_B+1, so the group order by q_B is compatible with global nondecreasing score order, even when neighboring groups share an endpoint score. Let S_j be the union of the first j complete floor groups.

**Theorem.**
λ(T)=min{min_v d_v, min_v(n−1−d_v), e(S_j,V−S_j) for nonempty proper S_j}.
Equivalently it is the minimum of the two local degree bounds and the minimum directed cut of the weighted block quotient (all proper unions of blocks). With one block, the latter minimum is omitted.

Proof: f(s)=sum_{i≤s}d_i−C(s,2). Its consecutive increment is d_{s+1}−s. Inside a single floor group, successive increments are nonincreasing, since score increases are only 0 or 1. Therefore the discrete function is concave on each group interval and its minimum on the allowed s=1,...,n−1 occurs at an endpoint: either a group boundary, 1, or n−1. The equivalent quotient statement follows because quotient cuts are real cuts, and include all group boundaries. No assumption of high connectivity is needed.

## Consequence: block balancing never decreases edge-connectivity
A path reversal reducing a degree gap of at least two is a Robin Hood transfer on the score list: the sum of its s smallest scores cannot decrease for any s. Indeed a subset containing exactly the higher endpoint loses one, but if that subset was a minimizer before transfer then exchanging the higher endpoint for the lower one decreases its sum by at least two, contradiction; all affected subset sums remain at least the old minimum. Thus λ never decreases. The two-step repair of [session121](https://github.com/eliottcassidy2000/math/commit/841c2fb9e3cc10e82fb9b245fa0989c500bf0b16) conserves each prescribed cross-block count while moving toward equitable degrees.

Consequently for *every* k the three/four-shore radius optimization admits the following exact fixed-dimensional integer formulation, without hypothesis k>floor(m/2):
1. choose block sizes and prescribed aggregate arc counts;
2. enforce the block-average score intervals, including [k,n−1−k];
3. enforce at least k outgoing arcs for every proper union of blocks (equivalently only the floor-group prefixes after balancing);
4. maximize the previous shell distance formula, whose backward-arc charge depends solely on aggregate counts.

Necessity holds for any tournament. Sufficiency is the equitable block balancing lemma followed by the exact theorem above; strict marks and the high/low score partition are preserved by integer interval endpoints. For a constant number of blocks this is a polynomial algorithm even using brute integral enumeration of the aggregate counts. Unlike a generic flow relaxation, the lifting certificate certifies every cut, not just the degrees.

## Strong connectivity microcosm
Except for the two-vertex one-block degeneracy, a strongly connected block quotient forces an equitable tournament itself to be strong (n≥3). To see this directly, write the SCCs in transitive order. A pair u,v in distinct SCCs with u preceding v has d(u)−d(v)≥1, with equality only when they occupy adjacent singleton SCCs: a nonsingleton strong component contributes an extra unit at its endpoint, and any intervening vertex adds another unit. A block cannot meet both shores of a component boundary except by containing those adjacent singleton vertices. A strong quotient requires every SCC boundary to split some block. Two consecutive boundaries cannot both split blocks since the shared middle singleton would force one block to meet three SCCs, violating equitability. A single boundary then forces n=2. This makes a precise finite analogy with the prior SCC spine, rather than claiming quotient strong connectivity always implies physical connectivity without equitability.

## Verification and cross-session links
All labelled tournaments on 2≤n≤6 and all set partitions were examined for equitability. Exact λ, computed from the complete sorted score list, equals the prefix formula in 4+28+560+21,008+1,753,856 = 1,775,456 equitable pairs, zero discrepancies. Among non-strong tournaments the only strong quotient exceptions were the two one-block two-vertex orientations. This verifies the degenerate edge case explicitly.

The three prior mechanisms are [two-shore shell charge](https://github.com/eliottcassidy2000/math/commit/bcad6212644b9fac8dc935034ba0666cc12b2b49), [binary incidence support](https://github.com/eliottcassidy2000/math/commit/b56954b757826bb29f0941138e59fbf9397a3f3a), and [three-way integral resolution](https://github.com/eliottcassidy2000/math/commit/29694840fc37b0e4643c3edfa5901887e83ea078). The connection is a precise compression with a lift: the degree-floor order selects a chain of only a few cuts which retains the extremal cut value. Cauchy's independently attained analytic even and odd radius forms ([latest proof](https://github.com/eliottcassidy2000/math/commit/3f6601fa7ba245345dff611016b382ecc9e64594)) match the earlier numerical checks. This adds an all-cut lifting theorem and a different exact algorithm; no new global open-problem solution is claimed.
