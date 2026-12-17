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
