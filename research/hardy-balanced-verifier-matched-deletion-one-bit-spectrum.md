# Deleting one matched pair reads the one-extra-probe spectrum

The [balanced paired-exchange bound](https://github.com/eliottcassidy2000/math/blob/d03d79cea32ecd6d3ee47a15ba5ecd3d75906aca/research/singleton-balanced-paired-quadratic-full-defect-onset.md) limits defect to two. The following gives the exact one-read gap and cover spectrum when the matching quotient is strongly connected.

Include the base shores X,Y, and for each bipartite comparison xy include Y−{y}+{x} and its complement. In each connected component i, fix a perfect matching of size s_i; label pairs x_j,y_j. Form D_i on pairs, with arc j→l for comparison y_j x_l. Assume every D_i is strongly connected. Write U_D(z) for the sum of z raised to the number of vertices in a successor-closed subset, over all such subsets including the empty one. Define
```
W_i(z) = Σ_(p in D_i) [ U_(D_i−p)(z) + z^(s_i−1) U_(D_i−p)(1/z) ].
```
The number N(k) of labeled multiplicity vectors at cost 2k+1 passing all tests has series
```
Σ_(k≥0) N(k) z^k = (Σ_i W_i(z)) / ∏_i (1−z^s_i).
```
At exact levels E=⟨s_1,…,s_l⟩ the defect is zero as usual. Elsewhere the defect is one iff N(k)>0, and two otherwise. For one component the one-read feasibility residues are exactly the successor-closed subset sizes after deleting some vertex, or their reflections r→s−1−r.

## Proof

Choose X as the heavy shore (weight k+1), so Y weighs k. Every comparison requires 0≤x−y≤1 for its endpoint weights. Differences across the matching sum to one, so precisely one pair p is split; all other pairs have equal weights. In an inactive component comparisons order the common pair weights along the arcs, and strong connectivity makes them uniform.

For the active component set y_p=t, x_p=t+1. Simple paths from p to a vertex j≠p and back give lower and upper bounds t and t+1 on the common weight at j. On D−p the pairs at weight t+1 therefore form a successor-closed set. Conversely, use any such set: arrows incident with p impose no additional restrictions, since y_p is low, x_p is high, and all weights are in {t,t+1}. The light demand here is s_i t+|A|. Choosing Y as heavy reverses all arrows, and taking complements of subsets yields the reversed polynomial. The orientation, pair, offsets, and subset are uniquely determined by the labeled cover, so multiplying the independent offset series and summing the active terms proves the formula.

At cost 2k both shores weigh k, all edges impose equality, and connectedness gives E. At cost 2k+2 both shores may each have k+1: place all reads on one component and round its uniform weights on each shore separately to two consecutive integers. Every comparison can lose at most one, hence passes at level k.

## Same exact clock, different gaps

Complete cross comparisons give only empty and full sets after deletion, so in one component the defect is zero at residue 0, one at residue −1, and two elsewhere. The matching plus a directed ring instead gives a directed path after deletion, with one successor-closed set of each size. Every nonexact level then needs precisely one extra read. For s≥2 the ring uses 2s comparisons, the least under the strong-connectivity hypothesis: in addition to the matching, each pair must have an outgoing nonloop arc; equality forces one directed cycle.

Components of sizes 5 and 8 have the same exact levels and onset 28 in both architectures. But replacing complete graphs by rings changes the defect at level 2 from two to one, and eliminates every two-read gap. A strongly connected tournament can also furnish the matching quotient: the marked vertex-deletion condensation, not the number of tournaments, is what governs this readout.

Tested all 1,625 strongly connected labeled directed graphs on two through four vertices with optional nonloop arcs: direct enumeration of nonnegative X/Y multiplicities agreed at every base residue in both orientations (12,960 checks). This says nothing about fixed Rule 30 offsets or matching quotients without the connectivity hypothesis.
