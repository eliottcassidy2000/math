# Erdős #600: an edge-dependent prefix gate reaches 751/2430

The four-state worst-case suffix ledger treats all 180 second-axis insertions as a bundle. Split the bundle by the actual suffix chord. Starting with [the 240-edge seed](https://github.com/eliottcassidy2000/math/blob/051daba6864bb5d34f9b474e3ae475ec27699f24/05-knowledge/results/hadamard_erdos600_240_insertions_and_clean_gate_80_over_263_20261212.md) and [the 28-contact mixed gate](https://github.com/eliottcassidy2000/math/commit/0201e6d7488906dfeb942c69405f4752d438023b), the finite greedy replay below adds 2,070 **more** second-axis choices, retaining all preceding and succeeding insertions. The six-page cap persists in every dimension, and the gain tends to
```
223/729 + 2070/810^2 = 751/2430 = 0.3090534979...
```
At depth two the gain is 240/810 + 7110/810², already above the original limiting ratio. This is not an optimum claim or a result on the extremal function itself.

## Exact local rule

Let J be the first seed and B the uniform second seed. Every first-axis gate for a second-axis insertion is a quiet old edge of G relative to J. This prevents two-new triangles between axes one and two. In a single axis, two-new triangles are excluded by the seed property, independently of gating. For all later insertions use the original masks: the quiet 28-mask at axis one, and the full clean-triangle gate for B at every subsequent prior axis. This rules out any two-new triangle involving a novel second-axis insertion and an insertion at a later axis: the second coordinate would otherwise close a triangle containing a B-edge and a gate contact whose old triangle is wholly quiet.

To check old pages, fix the unique old triangle of a tested first-axis old edge e. A second-axis insertion gated by a neighboring old edge in that triangle uses the tested endpoint they share. Its individual suffix chord contributes a unit to each old oriented two-edge witness contact through that chord. Maintain one ledger for each of the two bijections matching the endpoints of e to the endpoints of the tested second-axis edge. Each ledger sums the charges from both live endpoints for that matching. Reject an increment if it would exceed the remaining capacity 5 minus the first-axis charge. Merging the two matchings would incorrectly reject some baseline gates. A later insertion can add charge only when the tested second-axis edge and both its triangle legs are quiet or clean as needed: if its first two tested endpoints pass, the tested second-axis contact belongs to a wholly clean old triangle of B; if one passes, the same holds because one of its triangle legs is marked clean. Then no B-chord can charge the tested second-axis edge. Thus no later charge accumulates on an edge carrying a novel second-axis charge. The first-axis charge and the original later schedule are legal by the cited mixed-gate proof.

The new edges remain saturated by all-old witnesses. At an active axis there are six witness choices, and at every other coordinate an old edge has just one, so excluding two-new triangles suffices for their cap.

## Deterministic replay

Take G, vertex order and the 240 seed codes from the cited seed. Enumerate old triangles lexicographically; for a given triangle list its edges as (v1,v2), (v0,v2), (v0,v1). Enumerate the 180 B chords lexicographically (equal residue modulo 9, opposite sides of mask 15 on the quotient). For each triangle initially install all B-chords on its old edges in the original 28-mask. Visit its other quiet edges in the listed order; visit the B chords in order; keep a choice exactly when adding it does not violate *any* tested old edge-pair's remaining capacity. To add a gate choice (f,b), for each of the two neighboring tested edges e in the triangle, put t=0 or 1 according as the common endpoint f∩e is the lower or upper endpoint of e. For each old witness w of b, visit the two old edges r=(x,w),(y,w); set s=0 if the endpoint of b is the lower endpoint of r, or 1 if it is the upper endpoint. Increment the cell (e,r,t XOR s). Reject the entire choice if any visited cell would exceed 5 minus the first-axis charge of e. This is the simultaneous count for the two possible endpoint matchings, not a separate bound for charges at each endpoint.

The 27 extra gate keys and the accepted-chord counts are
```
{"2":45,"249":54,"413":54,"987":54,"1151":126,"1398":54,"1725":54,"1889":54,"2215":117,"2463":54,"2627":54,"2954":126,"3037":117,"3201":126,"3365":54,"3939":54,"4677":126,"4841":54,"5168":54,"5251":117,"5413":54,"5415":54,"5579":54,"5660":54,"5906":126,"6153":126,"6317":54}
```
Their sum is 2070; the original 28 gates contribute 5040 second-axis choices. No new mask is applied to third or later axes.
