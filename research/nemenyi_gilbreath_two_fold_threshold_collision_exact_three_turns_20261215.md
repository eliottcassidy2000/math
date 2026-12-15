# Exact three-turn criterion for a Gilbreath threshold collision two folds apart

Let R_(t+1)(i)=|R_t(i+1)−R_t(i)|. Name each within-row distance by its row and its two column indices. Fix an open fold chamber of real input tapes, with all signs used below strict. A distance in row t and a distance in row t+2 are identically equal on that chamber **exactly** in the following configuration:

- the row-t edge is (i,i+4), and the row-(t+2) edge is (i,i+2);
- writing a,b,c,d,e for the five consecutive row-t entries, each of (a,b,c), (c,d,e), and (a,c,e) has its middle strictly above or below both neighbors.

Thus the two-fold collision has one exact local detector even if every earlier row has turns. Accidental numeric coincidences are not included.

## Proof

On any open initial chamber, the linear map onto row t has full row rank. Each single fold is a forward-difference matrix followed by multiplication of rows by signs; it is surjective, and the product of these surjections is surjective. Thus all identities of linear forms in the row-t variables can be checked there without assuming earlier monotonicity. Equality of absolute values of two forms on a nonempty open set implies equality up to one overall sign.

In row-t coordinates a twice-folded cell at j is supported on j,j+1,j+2. Its endpoint coefficients have absolute value one, and its middle coefficient has absolute value zero or two: zero exactly when the input triple has a strict turn. Consider two such cells at j<k. Their difference has nonzero coefficients at j and k+2, so the only possible edge in row t that matches has those ends. If k−j≥3 the supports are disjoint and at least four coefficients survive. If k−j=1 the middle column j+1 has a coefficient of magnitude one from the second cell and zero or two from the first, so it cannot cancel. If k−j=2, both middle coefficients must vanish independently, and that is precisely the two local turns on overlapping length-three blocks. The two folded cells then read |c−a| and |e−c|. Their difference in absolute value is identically |e−a| exactly when c is a strict turn in the stride-two triple. This proves the criterion and supplies a linear hyperplane exclusion for any other numerical coincidence between those two rows.

## Additive defect and an actual prime witness

Count strict turns where the next row is included, and count all three-turn configurations where the row after next is included. The full sweep rank is at most the number of named edges minus **both** counts. To see additivity, draw the previously known one-step collisions as equalities between a gap-two edge and a gap-one edge, and the new two-step collisions as equalities between a gap-four edge and a gap-two edge. A gap-four name is used only once and each gap-two name has at most one outgoing one-step link. The equality graph is a union of paths, so every listed equality removes a separate read, even when two explanations share a gap-two name. Zero distances or accidental coincidences can only decrease rank further.

For the six actual consecutive primes 113, 127, 131, 137, 139, 149, the half-gap row is (7,2,3,1,5). Its first two folds are (5,1,2,4), (4,1,2). The edge between 7 and 5 and the edge between 4 and 2 both give distance 2 by the exact three-turn identity. These are positive distances and no two entries within any of these three short rows coincide. A signed-coefficient replay checked 209,685 named pairs on length-nine tapes, finding 13,329 two-fold collisions, all accounted for by the criterion.

## Placement in the project

The [adjacent-turn bound](https://github.com/eliottcassidy2000/each-problem/blob/c4486b6af607c680fa43951a83d8b6534bc0eb57/gilbreath/threshold-sweep-turn-collision-exact-last-layer.md) charges gap two versus gap one; the independent [dyadic support test](https://github.com/eliottcassidy2000/math/blob/6714f25dd84ffcaa281298ae9e56649fda033923/research/heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md) restricts the gap at every depth. The present test determines exactly which signs give the two-step resonance and certifies it on an actual prime block. This is a threshold-readout constraint, not a statement about the first-column wall. A next problem is to classify the longer dyadic resonances locally and to quantify how many of these three-turn configurations can be forced in actual prime panels.
