# Distinct XOR reports with physical corruption: exact at minimum label inventory

This combines the [distinct-report cut frontier](https://github.com/eliottcassidy2000/math/blob/005f5c527d636899f51cf45f93c67ef468dab68b/research/gilbreath-paired-report-distinct-bank-harary-frontier.md), the [five-band two-layer construction](https://github.com/eliottcassidy2000/math/blob/e08a44fec64781a8c25059e01e05802931dd5e6b/research/gilbreath_288_two_layer_persistent_label_and_report_faults.md), and the [terminal localization lemma for physical threshold probes](https://github.com/eliottcassidy2000/math/blob/949e4cc7db1f196909a10c25f7b51ce012eee9b1/research/gilbreath-ordered-prime-label-guards-many-bands-fault-laws.md). In particular distinct reports at the **minimum physical inventory** do not stop when the report distance exceeds the size of a boundary bundle.

## Model and exact table

Let an ordered guard have k≥1 true status changes, and suppose each boundary offers at least c=2e+1 physically distinct labels realizing its threshold on the promised set. At most e physical label bits can be changed persistently before computing the reports, then at most f individual reports can lie and s reports can be erased. Put D=2f+s+1. Use the minimum physical inventory N=k c (exactly c labels at every boundary), no repeats of any report, and allow singleton reports via the one trusted constant dummy. The exact minimum number of reports is:
```
k even, 1≤D<N:  N D/2.
k even, D=N:    N(N+1)/2.
k odd,  D=1:    (N+c)/2.
k odd, 2≤D≤N:   (N+1)D/2.
D>N:            impossible.
```
If singleton reports are disallowed, odd k is impossible and the even-k row stops at N−1. No optimality is claimed when trading this minimum physical inventory for a larger one.

## Lower bounds from realizable residual differences

Each boundary requires at least c physical labels, since its opposite neighboring candidates differ only there and two e-fault physical corruptions could otherwise make all inputs agree. With exactly c, a neighboring opposite pair can be made to differ at just one *arbitrary* physical label in that boundary: change the remaining c−1 bits and split them into sets of size e on the two sides. A report graph therefore needs degree ≥D at every physical vertex. Its edges are distinct pairs and singleton-to-dummy reports; the distance is the number of edges leaving the residual difference set.

For odd k the extreme placements have opposite verdict and differ on every physical label, so even without physical corruption the dummy needs degree ≥D. For D=1 we can improve this: the dummy component must contain at least c physical vertices. Otherwise take those at most c−1 vertices out of the full physical difference by an allowable split of physical faults. The vertices still differing are then a union of entire non-dummy graph components, and every report agrees. A dummy component with m≥c physical vertices needs at least m edges. The other N−m physical vertices have degree ≥1, so the total is at least m+(N−m)/2≥(N+c)/2. For even k, at D=N every physical vertex must see all N other available vertices, forcing the complete graph. D>N always exceeds an individual physical degree.

## Universal construction

For even k and D=1 match the changing boundaries in pairs, then match the c labels across each such pair. For odd k and D=1 do the same, attaching each of the c labels at the leftover boundary to the trusted dummy. An opposite pair spans an odd number of boundaries, so this bank sees at least c differences before physical faults. Each physical flip can remove at most one report difference here, leaving a nonzero difference.

For D≥2 and even k with D<N, use a simple connected vertex-transitive D-regular graph on the N physical labels. For odd k use such a graph on the N+1 vertices including the trusted dummy, and for even k at D=N use the complete graph including the dummy. On an even number of vertices, explicit examples are the circulant graphs with offsets ±1,…,±floor(D/2), plus the antipodal offset for odd D. They are connected for D≥2.

For completeness their edge connectivity is D: take a minimum cut and a smallest shore A among all minimum cuts. Two intersecting translates of A must coincide, since their union is proper and cut submodularity would otherwise give a smaller minimizing intersection. The automorphisms preserving A thus act transitively on it. If |A|≥D, its positive common external degree already gives at least D edges. Otherwise the cut has size at least |A|(D−|A|+1)≥D. This proves the needed graph property without an external construction theorem.

The two physical corruptions toggle at most c−1 coordinates of the initial difference set. That set initially contains c times an odd number of real boundary bundles, so it cannot become empty. If k is even without a dummy, the complement initially contains at least one bundle and cannot become empty either. If there is a dummy it never changes. Therefore every residual difference is a proper nonempty cut of the chosen graph and has at least D report differences. This proves sufficiency for all e,f,s in the table.

Example: the five-band mod-192 chart at one persistent label fault has N=12. The known 18-report cost at D=3 is not a distinct-pair saturation point. D=4 takes 24 distinct reports, and D=11 takes 66 with no dummy. D=12 is possible with all 78 pairs including the dummy. These are fixed-report statements, not a resolution of the pooled adaptive conjecture.

## Pooled post-guard localization has no additive e bound

This contrasts with the physical-threshold lemma, without contradicting the small five-band minimax observations. Take alternating passing and failing bands with m passing bands. Test each isolated failing interval by its paired boundary XOR, D times with D=2e+1 for e report lies and no erasures. Majority decides the guard with certainty. On the complete all-zero terminal transcript every passing band remains compatible with **all e lies still available**. Thus further binary localization, even allowing arbitrary queries, requires q satisfying
```
m Σ_{i=0}^e binom(q,i) ≤ 2^q.
```
For each candidate the different lie positions yield distinct reply strings even in an adaptive tree padded to fixed length; different candidates must reach disjoint output strings. Already at e=0, ceil(log₂ m) more reads may be needed. The physical proof charges the opposite-verdict cut between surviving placements; a pooled interval can certify only the rejected bands and leave all passing bands untouched. This is a terminal-transcript separation, not an assertion of equality or separation between the global decision and localization optima for five bands.

Bundled archive draws: [the affine round-robin bank](https://github.com/eliottcassidy2000/math/commit/4cc2f76fee43d0134b8464a8f71bd132e3c2a277) provides a separate named matching comparison, [adaptive Pollock readouts](https://github.com/eliottcassidy2000/math/commit/0719985c7d0032b340a2a0a0ca1894df98be8e14) count actual distinct probes, and [the tournament hole survey](https://github.com/eliottcassidy2000/math/commit/45a5101cd69bc1b0346c42f0e18104de464b276b) illustrates why pooled observations may collapse a meaningful output distinction.
