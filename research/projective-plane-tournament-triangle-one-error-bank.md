# Exact one-error triangle bank on the five-flag projective plane

The [unpaired five-flag bank](project-zeros-unpaired-simplex-design-tetrahedron-projective-plane.md) is the six-point triangulation of RP². Its ten faces form one shore of the twenty triangles of K₆; the nonfaces form the other. This gives a finite tournament readout with a sharp one-report fault budget and an unexpected constraint on balanced banks. It is not a claim about the complement-paired bank or global arithmetic descent.

## What is read

Fix a reference orientation of K_v, and encode a tournament by its arc reversals x relative to that reference. A triangle reports the XOR of its three arc flips. It does not report whether the induced tournament is cyclic. A cut reversal changes either zero or two flips per triangle. Conversely, if the triangle reports of two tournaments all agree, switch across a cut to zero their differences at the edges from one anchor vertex. The triangle through that vertex and any remaining edge then zeroes the remaining edge. Thus the full reports identify the labeled tournament modulo cut reversals.

On every four vertices the XOR of the four triangle reports vanishes. A nonzero difference word has full weight at least v−2: from one active triangle abc, each exterior vertex w forces at least one of abw, acw, bcw to be active. A single edge flip attains v−2.

## Removing triangles and retaining distance v−3

For v≥5, omit a set of distinct triangle reads. The punctured bank has distance at least v−3 if and only if the omitted triangles are pairwise edge-disjoint. Indeed if two omissions share an edge, a flip of that edge alone has surviving weight at most v−4. Conversely, if an active triangle abc was omitted, every exterior witness from the four-vertex identity shares an edge with abc and must be retained. There are at least v−3 different retained witnesses. If no active triangle was omitted, the full v−2 bound applies. A nonempty edge-disjoint omission set gives distance exactly v−3, by flipping an edge of one omitted triangle.

This is the general fixed-bank criterion at weighted report-fault budget v−4 (an incorrect report costs two and a known erasure costs one). The optimal omissions are largest edge-disjoint triangle packings. Faults here corrupt read reports, not the underlying orientation or its sensors.

## Six vertices: sixteen reads, or eighteen if the shores must balance

At v=6, one error requires distance three. At most four triangles can be omitted: five would partition K₆'s edges into triangles and make every vertex degree even. Four are possible, e.g. 013, 024, 125, 345. Therefore exactly sixteen distinct reads suffice and are necessary.

For the projective-plane model, name point 5 at infinity, with cyclic link 0,1,2,3,4. Its ten faces are ii'5 and ii'j, where i'=i+1 and j=i+3 are read modulo 5. A four-triangle packing uses degree four at every vertex: each vertex occurs at most twice and the total incidence count is twelve. The unused edges form a perfect matching. Across the three unmatched-pair coordinates, the triangles are the four octahedral faces of one binary parity. Each of the fifteen matchings permits just its two parity classes: after choosing one tuple, neighbors at Hamming distance one are forbidden, and each of the three remaining allowed edge-disjoint choices must differ in exactly two coordinates. There are thus thirty maximum packings.

Their counts by number of projective faces omitted are 5, 10, 0, 10, 5, at 0 up through 4. The short exhaustive check below verifies the distribution independently from the thirty-packing count. In particular no optimal sixteen-read bank takes eight faces and eight nonfaces. A balanced bank can instead omit the disjoint face 015 and nonface 234 and has nine reads on each shore. Eighteen is minimal under that extra constraint, since a balanced total is even and sixteen is impossible.

There is a separate topological loss in reading just the faces: the ten face boundaries have one relation over F₂ (their full sum), as each edge belongs to two faces and the dual graph is connected. They thus have rank nine, while the full cycle space of K₆ has dimension ten. Every nonface is a nonzero generator modulo face boundaries: the automorphisms are transitive on faces and hence, by complementation, on nonfaces. For face transitivity, every point-link is a pentagon and its cyclic order forces the full design, so maps between such links extend to design automorphisms. If all nonfaces were boundaries, every graph cycle would be a boundary. In the clean case one nonface restores the single lost bit. The sixteen and eighteen budgets address the different task of full robust recovery without trusted face reports.

The four-vertex tetrahedron has all four triangles, with full distance two: its triangle reports can detect one lie but cannot correct one. This gives a precise distinction between the tetrahedral and projective-plane models and between four-vertex coherence and robust readout.

```python
from itertools import combinations
from collections import Counter

triangles = list(combinations(range(6), 3))
faces = {
    tuple(sorted(t))
    for i in range(5)
    for t in [(i, (i+1)%5, 5), (i, (i+1)%5, (i+3)%5)]
}
hist = Counter(
    sum(t in faces for t in omit)
    for omit in combinations(triangles, 4)
    if len({e for t in omit for e in combinations(t, 2)}) == 12
)
assert [hist[k] for k in range(5)] == [5, 10, 0, 10, 5]
assert (0,1,5) in faces and (2,3,4) not in faces
```
