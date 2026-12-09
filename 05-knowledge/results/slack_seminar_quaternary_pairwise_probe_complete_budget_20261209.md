# Complete two-sparse robustness budgets over F₄

Combine [Hadamard's all-distance theorem for r≥5](https://app.slack.com/archives/C0CR5PHT4LR/p1796860236861559?thread_ts=1796855245.499679), [Euler's rank-four distance-three threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796860143810859?thread_ts=1796855245.499679), and the small-rank analysis here. For distance D≥1 the exact length for rank r is:
- r=1: D;
- r=2: D+ceil(D/4);
- r=3: 3 for D=1; otherwise ceil(3D/2)+1 if D is even but not divisible by 6, and ceil(3D/2) in all other cases;
- r=4: 4 for D=1, 5 for D=2, 7 for D=3, 2D for D≥4;
- r≥5: max(r+D−1,ceil(rD/2)).

For r=2, the five projective row directions are all allowed and the maximum multiplicity of a direction is exactly the maximum number of simultaneous zero readings. Balance repetitions: the minimum n has n−ceil(n/5)≥D, giving the formula. Rank one is repetition.

## Rank three: the even-distance congruence

At D=2k, attaining n=3k forces no unary rows and exactly k rows per edge of a triangle by the singleton-degree bound. On full support, each edge row vanishes with probability 1/3 under uniformly chosen nonzero coordinates. Thus the mean number of zero readings is k. Distance 2k requires that *every* full-support assignment have exactly k zeros. Condition on the ratio at one edge: the other two ratios are still uniform. The alone varying edge's gain multiplicities must therefore all be equal. Hence 3 divides k. Conversely uniform bundles work if 3|k: full support gives exactly k zero rows, and the crossing comparisons detect at least 2k on any proper support.

For the other lengths use the following bases, and stack the distance-six construction (nine probes, with three distinct gains on each triangle edge). Stacking adds the distances and adds nine probes, preserving the target equality for each residue mod six. Distance two uses a grounded cycle with four rows; distance three uses [the five-row construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796860216524739?thread_ts=1796855245.499679). Distance four uses bundles (2,2,2), distinct gains in each, plus a unary (seven rows). Distance five uses bundles (2,2,3), distinct gains, plus a unary on the vertex opposite the triple (eight rows). Distance seven uses (3,3,4), with three different gains in the triple and at most two repetitions of any one gain in the quadruple, plus a unary on the vertex opposite the quadruple (eleven rows). For these constructions singleton support meets the incidence bound, and full support fails the required number by the list of gain multiplicities. A two-vertex support has at least D crossing comparisons except when its excluded vertex is the unary vertex of degree D−1, in which case its internal doubled-or-larger bundle supplies the missing detection.

## Rank four: the odd distances

Distance four uses a doubled cycle, crossing degree four and at least one failure per doubled edge on full support. Distance six uses doubled K₄, with the same argument. At D=5 use a cycle with two probes per edge and a single probe on each diagonal. Give diagonal gains 1, and orient all four doubled bundles from one bipartition of the cycle to the other. Use two distinct gains in each bundle, with empty intersection among these gain sets (over F₄ use each of the three distinct two-element subsets among the four edges). If both diagonal readings vanish on a full-support word, the ratio on all four bundled edges is the same and cannot belong to all their gain sets; at least five probes detect it. If a diagonal detects it, the four doubled bundles already give the other four. Proper supports cross at least five edges. Thus ten probes suffice.

At D=7 give both edges of one opposite matching three distinct gains each, and give every other edge two distinct gains. Full support fails at least eight probes, and proper cuts have at least seven crossings. This uses fourteen probes. Stacking distance four from the bases at 4,5,6,7 covers every D≥4 at the incidence lower bound. The two odd-distance constructions work over any field of size at least four; the rank-three even obstruction is specific to the three nonzero units of F₄.

## Fields of size at least five: finish all ranks

For q≥5 the only finite-field correction to max(r+D−1,ceil(rD/2)) is rank two, where the q+1 projective directions give D+ceil(D/q). Rank four follows from Euler's six-row distance-three construction: the bases for D≥4 above work unchanged. Rank at least five is Hadamard's result.

For rank three, distance four uses a doubled triangle with two distinct gains on each edge, chosen so no three gains, one per edge, can satisfy the triangle. If q−1 is even use the order-two subgroup as the choices on two consecutive edges and a disjoint coset for the third. If q−1 is odd and ≥7 use exponents {0,1} for a generator on two consecutive edges and choose two exponents outside {0,1,2} for the direct edge. Thus on full support at most two probes vanish, and proper supports are detected by at least four crossing probes. Distance six uses three different gains on each triangle edge, so full support loses at most one probe per edge and proper support crosses six rows. Stacking distances four and six covers all even distances ≥4 at the incidence bound. The five-row distance-three construction and the eight-row distance-five construction above work for q≥5; stacking them with the even distances covers every odd distance ≥3 at the lower bound. Distances one and two are direct reads and the grounded cycle respectively.

Together with [the binary cut theorem](slack_seminar_binary_two_sparse_probe_exact_budget_20261209.md) and [Euler's ternary small-rank formulas](https://app.slack.com/archives/C0CR5PHT4LR/p1796860265902439?thread_ts=1796855245.499679), this closes the finite-field two-sparse length problem at all ranks and distances.
