# Complete distance-three two-sparse probe budget over F₃

For r live ternary components and distance three, the exact minimum number of probes (each reads at most two components) is
- r=1: 3; r=2: 4; r=3: 6; r=4: 7;
- r=5: 9; r=6: 10;
- r≥7: ceil(3r/2).

The first cases follow from the repetition or negative-cycle construction, [the rank-three result](slack_seminar_two_sparse_gain_probe_distance_20261209.md), and [the rank-four field threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796860143810859?thread_ts=1796855245.499679). Ranks 10 and higher follow from the [three-disjoint-triangle construction](slack_seminar_odd_field_pairwise_probe_budget_small_fields_20261209.md). This note supplies exact finite certificates for ranks five through nine.

A nonzero vector over F₃ is specified by its support and its ± signs there. Proper supports are safe if the unsigned comparison graph has cut size ≥3. For full support, identify sign patterns up to global sign. Let C range over graph cuts as binary subsets of edge indices, and let J be the set of negative-gain edges. The full-support minimum is min_C |C xor J| plus the number of unary rows. Switching J by a cut preserves this minimum, so after fixing a spanning tree only the non-tree signs need enumeration.

## Lower and upper for ranks five and six

The incidence lower bound gives 8 and 9. At rank six attaining it forces a 3-regular multigraph and no unary probe. At rank five attaining it with no unary forces degrees (4,3,3,3,3). With one unary, its vertex has comparison degree 2, and the support consisting of every *other* vertex produces weight only 2, regardless of the gains. More unary probes violate the incidence bound. Zero rows are also incompatible with these minimum incidence budgets.

The exact replay enumerates loopless labeled multigraphs of the two relevant degree sequences; parallel rows are allowed. For rank five, 72 graphs exist after fixing the high-degree label, 15 meet the proper-cut requirement, and the maximum full-support minimum among all signings is 2. For rank six the corresponding counts are 760, 70, 2. Thus at least one more row is necessary. The replay supplies cut-three graphs with full-support minimum two in both cases. Add a unary row to either such design; it detects every full-support word and does not harm other supports. This gives 9 and 10.

## Finite witnesses for ranks seven through nine

Each row stores its branch pair. The negative-edge lists index the rows starting at 0. Each pattern has cut minimum 3 and full-support minimum 3, directly verified over its binary cuts. It works over any odd-characteristic field as well: on a full support with values outside a single ± orbit, assign two signs independently in each ± orbit, so every satisfied edge is retained under the mapping into ±1, while an edge between different orbits was already unsatisfied.

- 7: pairs (01,02,24,25,46,01,15,36,34,03,56); negative indices (2,4,5,10).
- 8: pairs (56,02,12,14,37,05,45,27,07,13,46,36); negative indices (1,2,3,10,11).
- 9: pairs (34,02,06,05,27,48,68,17,35,26,45,01,18,37); negative indices (2,4,5,7,10,11,12).

The [exact verifier](../../04-computation/slack_seminar_ternary_pairwise_distance_three_20261209.js) evaluates the cuts and all required switch classes. It uses no floating point.
