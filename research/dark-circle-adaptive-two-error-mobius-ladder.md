# A Möbius ladder gives an asymptotically sharp adaptive two-error bank

After a clean anchor star, let r be the number of unresolved side bits, up to whole-word negation. Pair reads are XORs; allow at most **two** wrong extra answers and no pair rereads. The optimal adaptive extra budget has leading term 3r/2:

```
ceil(3r/2) ≤ budget ≤ 3r/2 + ceil(log₂(r/2)) + 12    (even r≥16).
```

For odd r≥17, solve on r−1 bits and then read the last bit against five recovered labels; the additive bound gains at most five. Unlike the [one-error ear theorem](./cauchy-dark-circle-adaptive-one-error-all-sizes-ear-construction.md), a transcript-counting bound alone does not give the leading constant here.

## Lower bound and first bank

On any full truthful transcript the queried graph must be 3-edge-connected. Otherwise flipping one side of a cut of at most two edges gives an alternate bit word that can follow the same transcript by spending at most two errors. This applies even to adaptive queries because identical earlier replies select the same next pair. In particular every vertex on that transcript has degree at least three.

For r=2k, first query the 2k-cycle and its k antipodal matching edges (a cubic Möbius ladder). A cut with two rim crossings is a cyclic interval; if its shorter shore has h≤k vertices, its matching cost is exactly h. A cut with four rim crossings can have total size at most four only if the matching cost is zero. Its shore is then invariant under the half-turn and projects to a single interval of the k-cycle. These observations classify all proper cuts of size at most four:
* a singleton star (size three);
* an adjacent pair of vertices (size four);
* a half-turn-invariant quotient interval (size four).

In particular the first graph is 3-edge-connected. Let the candidates be the bit words whose first-bank answers are within two errors of the received word.

## Finish when at least one candidate needs at most one error

A zero-error candidate is unique. Otherwise choose a candidate with one error, on edge e. Every other candidate has two errors and differs by a 3-cut, hence is obtained by flipping a singleton at an endpoint of e. There are at most three bit-word candidates and at most one remaining error. Preselect at most two logical pair comparisons separating the candidates: first choose a comparison that splits a triple, then separate the two that remain in its larger part. Read each logical comparison reliably by taking the majority of the path parities on three fresh length-two paths. Any two endpoints have at least r−8 common neighbors in the complement of the cubic first graph. Excluding the endpoints of both comparisons leaves at least six candidates when r≥16, so two disjoint groups of three intermediates can be used. The six or twelve physical pairs are fresh and at most one of their path parities can be corrupted.

## Finish when all candidates need two errors

There are no remaining errors. Fix one candidate and its two suspect edges E. Equally near alternatives differ by a 4-cut containing both of those edges: their old and new error sets must be disjoint. Among adjacent-pair cuts, there are at most four alternatives. If E has no common vertex, each such pair cut chooses one endpoint from each edge (at most four choices). If E shares a vertex, either that vertex belongs to the cut pair (at most its three neighbors) or the two other endpoints form the cut pair (at most one).

For the half-turn cuts, both suspect edges must be rim edges. If they are not an opposite pair, the two opposite edges of E specify the unique possible replacement set; this gives at most one further alternative. If E is an opposite pair, regard it as a boundary in the k-cycle quotient. Every quotient-interval alternative moves that boundary to some other boundary and flips the interval between them. Include the starting candidate as the unchanged-boundary option. Number the possible new boundaries from the old one around the quotient; a comparison between a fixed reference just after the old boundary and a second quotient vertex gives a threshold test on that number (normalize its answer by the starting candidate). Each such comparison can use a fresh named chord: for two distinct quotient residues there are two possible lifts of the second site, and at most one connects to a fixed lift of the reference in the initial ladder. Distinct binary-search midpoints yield distinct chords.

Binary search in at most ceil(log₂k) reads leaves at most one quotient-interval candidate, plus at most four exceptional adjacent-pair alternatives. If the binary search hits an answer pattern inconsistent with all interval candidates, it can discard them instead. Finish among the at most five remaining candidates with at most four distinguishing pair comparisons. Such pairs remain unread because the surviving candidates agree on every answer read since the first bank, and distinguishable bit words differ on at least one pair; in this case candidate pairs differ on four *first-bank* edges too, but a fresh pair always exists: every nontrivial cut in the complement of the cubic first graph is nonempty. Indeed that complement has minimum degree r−4 and is connected for r≥8.

This yields the displayed upper bound. No claims of exact additive constants or of correction when the anchor star itself is noisy are made.
