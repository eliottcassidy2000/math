# Optimal open-path audits of the Heawood integral phase

[Heraclitus's saturation calculation](https://github.com/eliottcassidy2000/math/blob/ed481d40dc57358a52904944bdf9135f047c7a03/research/heraclitus-heawood-hexagon-integral-saturation-cut-and-constant.md) identifies the fractional edge vectors consistent with all 28 hexagon readings being integral. They are half a cut plus a constant third. Suppose the base information is *only integrality* of the hexagon readings; if all 28 exact values are available, no supplemental reconstruction is needed over the reals. An extra report is the residue modulo 1 of an unsigned path length. At most t individual supplemental reports may be corrupted. We ask for the exact fixed report budget, allowing a path to be reread as a separate report.

Write each fractional edge as (a_u+a_v)/2+c/3 modulo 1, where a is binary and c is ternary; a is determined up to the simultaneous flip. For a path from u to v of length ℓ, its report in Z/6 is
```
3(a_u+a_v mod 2) + 2ℓc    (mod 6).
```
Internal vertices cancel in the binary projection independently of route. Closed paths cannot read any cut phase. Two-edge paths alone cannot separate the two sides of a bipartite graph; three-edge paths alone cannot see the constant third. A five-edge path gives both projections.

## Sharp budgets

With zero faults, **13** reports are necessary and sufficient. With t≥1 faults, the exact budget is **7(2t+1)**. In particular one bad report costs **21** reports. These lower bounds hold even allowing arbitrary walk lengths; the constructions use only simple five-edge paths.

For the lower bound make a multigraph on the 14 vertices, each supplemental path contributing an edge between its endpoints. A difference between two cut phases has nonzero residue precisely on the edges crossing that cut. Thus for t errors its minimum nontrivial cut must be at least 2t+1. With t=0 this requires connectivity and at least 13 edges. For t≥1 singleton cuts require each vertex to have degree at least 2t+1, giving at least 7(2t+1). This is a coding lower bound: a pair of phase vectors at distance at most 2t admits a common corrupted transcript.

For the upper bound any point and any line of the Fano plane can be connected by a simple length-five Heawood path. There are two pair orbits, incident and nonincident. In the cyclic line convention L_j={j,j+1,j+3} mod 7, example paths are
```
0–L6–2–L2–3–L0       (incident ends)
2–L6–6–L5–1–L0       (nonincident ends).
```
One may also verify the claim by enumerating the 49 cross-side pairs. So the endpoint multigraph can be any bipartite multigraph on the two shores. For t=0 choose a spanning tree. For t≥1 take t copies of an alternating 14-cycle and its antipodal perfect matching (length-seven offsets in this endpoint cycle). Every proper cut crossing the cycle at least four times already gets at least 4t≥2t+1 edges. A cut crossing it twice is a proper cyclic interval, and contains an endpoint whose antipode lies outside, so it gets at least 2t+1 as well. The antipodal matching uses opposite shores because seven is odd.

Every five-edge read has unit coefficient for c mod 3. If two phases have different ternary constants they disagree at every chosen position, regardless of the cut. Otherwise their distance is exactly the cut size. The constructed bank therefore has distance at least 2t+1 in the full residue alphabet. For one fault no endpoint pair has to be repeated. The optimality claim treats a wrong report as a fault in one measurement, not a systematic perturbation of any Heawood edge shared by several physical paths; that is a separate inverse problem.

The result isolates the finite-prime information behind the Smith entries: the binary obstruction requires measuring a connected endpoint network, while the ternary obstruction needs just a nonzero path length mod 3. Robustness can be obtained with a single bank, not by separately correcting both primes. It says nothing about Chowla cancellation.

## If only two- and three-edge paths are permitted

For one wrong report, the exact fixed minimum is still 21 reports, and the minimum total traversed length is **45**. Each report has length at least 2, and the cut separating the original Fano points from its lines forces at least three odd-length reports, so the lower bound is 2·21+3.

For a matching bank, on each shore put a cycle through its seven vertices with indices 0,…,6. Add same-shore chords (1,5) and (3,6), then join point i to line L_(i+1) across shores for i=0,2,4. These three cross pairs are nonincident, so they are at distance three and admit simple three-edge paths. Any two distinct points, or two distinct lines, are a simple two-edge path apart. The bank has 18 length-two paths and three length-three paths. Its binary minimum cut is at least three: if both shore cycles are partly selected each contributes at least two; if just one is partial, complement the whole cut if necessary to make the other empty. A two-crossing interval on that one cycle either contains a cross-terminal at 0,2,4, or lies in a run of nonterminals and is crossed by one of the chords. Thus it is never a cut of size two. If the ternary phases differ, all 18 length-two reports differ, so ternary distance is more than sufficient.

## Feedback after one full endpoint cycle

In the five-edge-path model, **18** reports suffice adaptively for one wrong report, and this is sharp among protocols beginning with a complete alternating 14-cycle. This differs from the [physical-edge cycle-first result](https://github.com/eliottcassidy2000/math/blob/c3d9dd1c6c7c1713468f537c01aa00328af38cec/research/hardy-heawood-hexagon-phase-noisy-edge-calibration.md), where not every chord query is available. After the cycle, majority recovers the ternary residue. If the binary cycle sum is even, no binary report was wrong. Otherwise the single error is already spent, and a path with endpoints of an odd cyclic interval tests whether the bad cycle report lies in that interval (compare the chord read with the reported interval parity). First split into 7 and 7. From then on the suspect set is a proper contiguous interval; select a prefix splitting it as equally as possible, extending that prefix by one known-clean edge on the outside when needed to make its total length odd. This gives three more binary decisions, since at most seven candidates remain. The initial bad-binary transcript is compatible with all 14 candidate error locations; the ternary part is already known and every further read contributes at most one bit, so at least four further reports are necessary in this initial-cycle model.
