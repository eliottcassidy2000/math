# The Petersen repair needs one more check if it must be XOR

For the [unique ten-row five-flag repair](./project-zeros-unpaired-simplex-design-tetrahedron-projective-plane.md), keep either all six bits including balance, or the original five bits. Append new single-bit reports. With an adversarial error in any physical or appended report, the exact additional reporter counts are:

| Kept bits | Arbitrary Boolean checks | XOR of fixed input bits |
|---|---:|---:|
| All six | 2 | 3 |
| Original five | 3 | 4 |

These are systematic extension budgets for the specified physical bank. They do not require any fresh evaluation of a corrupted old report: the additional channels report their own function of the underlying row, not of the received old bits.

Name the five points modulo five. The ten triangle supports are V_i={∞,i,i+1} and W_i={i,i+1,i+3}. As in [Euler's Petersen observer](./project-zeros-five-flag-petersen-exact-repair-observer.md), the six-bit distance-two graph has rim edges V_iV_(i+1), star edges W_iW_(i+2) and spokes V_iW_i. Puncturing ∞ turns just the spokes into distance-one edges; any nonedge originally has distance at least four and becomes at least three. Therefore correction is exactly the requirement that appended labels be distinct across rim and star edges, and differ by at least two along each punctured spoke. For all six bits every edge merely requires distinct labels.

## Arbitrary checks

With six bits one extra bit would two-color Petersen, impossible due to the rim pentagon. A three-coloring, encoded by two reports, is
    V=(0,2,0,2,1), W=(2,1,1,0,0).
These satisfy all three edge types.

With five bits, two extra bits would force each W_i label to be the bitwise opposite of the V_i label. Each rim edge forces distinct labels on V_i,V_(i+1); each star edge forces distinct labels on V_i,V_(i+2), because taking the opposite preserves inequality. So all five V_i labels must be distinct, impossible in four states. Three reports suffice: give V_i the three-bit representation of i, and W_i its bitwise opposite. Every spoke gains three, and both pentagons gain at least one.

## XOR checks

Write c_j for the column of an appended linear check matrix at site j. The possible distance-two difference supports in the six-bit bank are *all* two-subsets: the rim uses the five polygon diagonals, the star uses the five polygon edges (W_i versus W_(i+2) exchanges i+1 with i+2), and the spokes use {∞,i+3}. Their label differences are exactly c_i XOR c_j, and so the six c_j must be distinct. Three reports are both necessary and sufficient.

After puncturing, the ten polygon two-subsets still force distinct c_j, while each singleton difference occurs on a spoke and forces the associated c_j to have weight at least two. Only four length-three binary columns meet that weight, not five. At length four choose any five distinct weight-two columns. These prove the sharp budgets.

As a general transfer, if the smallest differences of a bank are all the two-subsets on a named register, XOR fault repair pays for an injective coordinate map rather than merely coloring a conflict graph on its states. Here the graph is only 3-chromatic, but its difference supports encode the complete graph on six coordinate positions. The missing balance bit changes this coordinate coloring to a weight-constrained one.
