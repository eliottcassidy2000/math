# The first support width beyond Clebsch: 41 edges on seventeen sites

**Exact finite result.** A triangle-free graph on 17 vertices with no K₂,₃ has at most **41 edges**, and a split vertex of Clebsch supplies 41. This extends the [support ceilings through 16](https://github.com/eliottcassidy2000/math/blob/181e191303fadd66df465c9ae6bc76f5ca2fa27b/research/erdos151_small_support_9_10_11_hand_ceilings_20261214.md) and the [Clebsch extremizer classification](https://github.com/eliottcassidy2000/math/blob/822563f3e09e34a349a89dd3ce1dece14ef3ee07/research/erdos151_all_extremal_small_support_graphs_induced_in_clebsch_20261214.md) by one width. It does not classify all 17-site extremizers or solve Erdős #151.

## Lower witness: split instead of append

Root the Clebsch graph at a vertex v. Replace v by adjacent sites v₀,v₁ and partition the five old neighbors between them, for example into sizes three and two. This retains every old edge except for moving some incidences, and adds one edge. No new triangle arises because the split neighbor sets are disjoint and the original neighborhood is independent. For two old vertices their common-neighbor count cannot increase, since the split parts are disjoint. For a new site and an old vertex not adjacent to v the count is bounded by its old count with v; for an old neighbor of v there are no common old neighbors with either new site, and the other new site can add at most one. The two new sites have no common neighbor. Thus neither forbidden subgraph arises.

## Upper certificate: 126 root-label charts

It suffices to rule out exactly 42 edges, since deleting edges preserves the two exclusions. Let Δ be the maximum degree and choose a root of that degree. Write A for its independent neighborhood and B for the shell. Each b in B has at most two A-neighbors, because three would be common neighbors of b and the root. A two-label subset cannot occur twice: its two labels would then share the root and the two copies. Two adjacent B-sites must have disjoint labels.

The only root degrees to consider are five and six. Degree at most four is excluded by the degree sum. At Δ=7 there are nine shell sites, so the known nine-site bound gives at most 7+18+14=39 edges. At Δ≥8 the crude bound Δ+2|B|+floor(|B|²/4) is already at most 40 and decreases thereafter.

* **Root degree five.** The degree sequence at 42 edges is sixteen fives and one four. Choose the root adjacent to the degree-four site. Its five A-sites send respectively 3,4,4,4,4 edges to B. The 11 shell sites carry 19 labels in total; there are eight full sites and three singleton sites, or nine full sites, one singleton, and one empty site. Pick the full pairs; the column sums determine the remaining singleton labels and the number of empty sites. Each shell site must have shell degree five minus its label count.
* **Root degree six.** There are 10 shell sites and at most 17 shell edges by the ten-site ceiling. Thus at least 19 labels are used. The shell is all full, or has nine full sites and one singleton. In the second case fix the singleton mark by relabeling. No A-site may appear more than five times, since it already sees the root. The shell still needs respectively 16 or 17 edges.

For either split, quotient the list of full-pair sets by permutations fixing the distinguished label. This retains four root-label charts at degree five and 122 at degree six. For each chart begin with all disjoint-label shell edges. If a triangle or three common neighbors appear, every admissible subgraph must omit a shell edge of this specific forbidden witness. Branch on those omissions. A deficit in edge count or in a prescribed shell degree is irreversible. At fixed prescribed degrees, a degree excess requires deleting one incident shell edge. The [exact replay](https://github.com/eliottcassidy2000/math/blob/c9d64ec8f731e9a05033e6b62f98628933fa72d3/research/erdos151_support_width_17_replay_20261214.cjs) exhausts these branches: 9,118 calls for the degree-five split and 60,282 for degree six. It also checks the explicit 41-edge split witness independently.

The dictionary changes at this width: the sharp witness is no longer an induced deletion of Clebsch. The root still reads pair labels, but a new vertex is gained by partitioning a neighborhood and paying one connecting edge, not by increasing the codegree allowance.

## Two further boundary checks

On 18 sites the same argument gives the rigorous interval **44–45**. For the upper bound it is enough to rule out 46 edges. Deleting any site would leave at most 41, so all degrees would be at least five. Maximum degree at least seven is impossible: at degree seven the ten-site shell has at most 17 edges and 20 root-label incidences, for a total at most 44; at degree eight or higher the smaller shell has an even lower bound (at degree eight use the nine-site ceiling 14, and at degree nine or higher the Mantel bound suffices). Thus the degree sequence at 46 edges would be two sixes and sixteen fives. At a six-site root the six neighbors send at least 24 incidences into its 11-site shell, since they already have at least degree five and form an independent set. But each shell site can take at most two root labels, giving at most 22 incidences.

An explicit 44-edge witness on labels 0–17 is below. In this encoding `a:b,c` means edges from a to the two larger labels b and c; only the listed edges are present.

```
0:5,9,11,13,14
1:4,7,9,14,16
2:4,6,16
3:5,7,9,15,17
4:5,10,11,15
5:6,12
6:7,8,14
7:11,13
8:9,11,12,15,16
9:10
10:12,13,17
11:17
13:15,16
14:15,17
16:17
```

Checking every pair gives common-neighbor count zero on adjacent pairs and at most two on nonadjacent pairs. The sites 2 and 12 have degree three. Deleting either reveals a 17-site extremizer **not** of the split-Clebsch form: it still has degree six somewhere, but has no degree-one vertex. A split Clebsch witness with degree six would put all five old neighbors on one side, leaving a leaf on the other. Thus the first width beyond Clebsch already admits more than a single split mechanism. This does not classify all extremizers.
