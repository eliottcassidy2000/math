# Universal parallel binary-coset theorem for extremal Davenport fibers in EVERY finite abelian group

2026-12-22. This removes the p-primary restriction from the [parallel code/delete-matroid theorem](https://github.com/eliottcassidy2000/math/blob/6d8fde997842110b50e45d5d488f7286ad74db4a/research/nemenyi-davenport-all-primary-extremal-parallel-code-cosets-deletion-matroid.md). The crucial mechanism needs no field, Lucas coefficients, or prime decomposition: **a physical position varying in one extremal fiber varies in every extremal fiber of the same sequence**. This makes all binary derivatives constant after conditioning on an information set.

## Statement

Let G be any finite abelian group, D=D(G), and S an indexed sequence of length D−1+t, t≥0. Suppose E(S)={g:N_g(S)=2^t} is nonempty, where N counts indexed subsets. Then there exists a single binary linear code C of dimension t on the indexed positions such that every extremal target fiber is exactly an affine coset of C. The theorem is unconditional in G and applies to sequences containing zero group elements. In particular if 0∈E(S), the family of zero-sum masks is exactly a binary linear subspace.

This does NOT resurrect the false conjectures 16 and 17. It gives a structural statement that applies to the counterexamples too, and imposes no disjoint-atom condition.

## Proof

We use only the lower bound in [Chang–Chen–Qu–Wang–Zhang, EJC 18 (2011), P133, Theorem 2](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/): a positive subset count in a sequence of length D−1+s is at least 2^s for s≥0. For completeness this bound itself has a short peeling proof: normalize the target to zero by reversing signs of columns in one representing subset (XOR the same mask on the domain). When s≥1 there exists a nonempty zero-sum by D. Delete a term in it; both branches for the normalized target have positive counts, so induction gives at least 2^(s−1) each. The base s=0 is tautological.

**Lemma A (completeness).** Every sequence with a nonempty extremal target set represents every group element. Normalize an extremal target to zero by the sign-switch bijection just described. When s≥1 select a term of a nonempty zero-sum subset. Both deletion branches are positive and their counts sum to 2^s, so both attain 2^(s−1). Keep deleting through s=0. The resulting length D−1 normalized sequence with exactly one zero subset is zero-free. It represents every g≠0, since appending −g must create a nonempty zero sum containing the appended position, and it represents zero by the empty subset. Thus the normalized original sequence is complete, and undoing sign switches translates its represented set without changing completeness.

**Lemma B (uniform physical activity).** If a position i occurs both selected and unselected in one extremal fiber of a length D−1+s sequence, s≥1, the shortened sequence after deleting i has extremal targets at both branch values. This is because the two positive counts sum to 2^s and each is at least 2^(s−1). By Lemma A the shortened sequence is complete, so EVERY original extremal target has two positive branches, which must both attain 2^(s−1). Thus i varies in every extremal fiber of the original sequence. The active-coordinate set is an invariant of the sequence, not of its extremal target. This is also the content of the paper's Lemma 5 after sign normalization, now phrased symmetrically.

**Uniform information set.** If t>0, some coordinate of any extremal fiber is active, as it contains 2^t>1 distinct masks. Remove that coordinate, and by Lemma B every extremal target splits into two extremal targets of the reduced sequence. Repeat choosing any active coordinate in any extremal fiber of the reduced sequence. After t deletions obtain a common set B of t indexed positions such that every assignment x∈F2^B occurs exactly once in every original extremal fiber. This is proved inductively: each chosen coordinate splits all current extreme subfibers into two equal extreme subfibers, and the final counts are one. The basis is selected observably by activity, not by assuming linearity.

For each position i outside B and each extremal target g, write its selected bit in this unique mask as f_{g,i}(x).

**Constant derivatives.** Fix b∈B. Condition on any binary assignment to the other t−1 basis positions, and delete those t−1 positions from S. The residual sequence R_b is the SAME irrespective of the fixed assignment or target g; only its residual target changes. Each such conditional fiber has exactly two masks, and length R_b=D, so it is an extremal fiber of R_b. Its two masks correspond to the two values of x_b. Consequently the derivative
f_{g,i}(x+e_b)+f_{g,i}(x)
is 1 iff i is active in that residual two-mask extremal fiber. By Lemma B for R_b this activity does not depend on its extremal target, hence does not depend on g or the fixed values of the other basis positions. Write the resulting constant as c_{ib}∈F2.

Therefore f_{g,i}(x)=f_{g,i}(0)+Σ_{b∈B} c_{ib}x_b, because one reaches any Boolean x from zero by successively flipping coordinates. All linear coefficients are independent of g. The basis coordinates themselves are x. This gives one common t-dimensional binary systematic linear directional code C, with a separate affine offset for each target. For t=0 every extremal fiber is simply a singleton and C=0. QED.

## Consequences

1. Every structural deletion result in the earlier primary theorem now holds for all finite abelian groups. In the normalized zero-equality setting put the binary matroid M on physical positions via their read forms. For any deletion A, the zero subset count is 2^(t−r_M(A)); minimal zero-free deletion sets are exactly bases of M. All maximal zero-free prefixes therefore have length D−1. For any extremal target g, deletion counts are zero or this same number according to a linear syndrome of its affine offset. This recovers graphic deletion-contraction as one special matroid carrier.
2. For odd-order G the original paper's Theorem 12 says all minimal zero sums are disjoint; the universal theorem now gives their common directional code across every extremal target. Alternatively if C contains u,v then their corresponding zero masks give 2σ(u∩v)=0, so for odd G the intersection also sums to zero. A binary subspace closed under intersection is a Boolean algebra of sets: each inclusion-minimal nonempty element is disjoint from the others and all words are their unions. The same argument works in any group with no nonzero order-two sums on intersections of zero masks.
3. **Closure obstruction for any G.** When zero equality holds, for u,v∈C, σ(u∩v) always belongs to G[2]. With all codewords containing the same intersection constraints, the bilinear intersection parity relation can be developed without assuming G primary. This is exactly why the rank-four C4 counterexample can overlap while odd-order ones cannot.
4. Each active coordinate and every constant derivative can be recovered by comparing just the paired extreme fibers of length-D residual sequences. The proof is a structural statement, not a claim of efficient enumeration of those fibers or a numerical formula for D.
5. Unnormalized extreme fibers differ by affine offsets; it is essential not to confuse a zero-target linear family after sign normalization with an originally nonzero-target fiber.

## Historical source routes

- [November paired occupation cuts](https://github.com/eliottcassidy2000/math/commit/710822ea9d79669770262c70f2118acc6bdfe8f0): condition on physical reads before comparing the remaining carrier.
- [December tournament triangle closure and path-cover reconstruction](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/05-knowledge/results/tournament_triangle_closure_reconstructs_path_covers_20261210.md): distinguish a local path axis from an aggregate count. Here the single conditioned axis has a globally constant derivative.
- [March endpoint-conditioned even-cycle vanishing](https://github.com/eliottcassidy2000/math/commit/9236511148700ffdce573cf834582300d8378735): preserve the conditional frame rather than infer marginal independence. Here the conditional target changes but the actual shortened sequence does not.

The theorem is independent of the recent p-group moment-decoder method and was motivated by its emergent exact deletion matroid. No numbered Erdős problem or general repaired Conjecture17 mixed-prime length bound is claimed.
