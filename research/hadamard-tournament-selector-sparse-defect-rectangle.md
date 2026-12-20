# Near-saturated tournament selector cuts have one incompatible rectangle

Give every tournament arc gain +1. Fix a bipartition of sizes a,b and consider mod m with even m≥6, forcing the two shores to have opposite residue parities. Only cross arcs can match. If a potential misses fewer than min(a,b) of the ab cross arcs, its labels have a four-level normal form: up to translating and reversing the residue coordinate, the two shores use **{0,2}** and **{1,−1}**. The pair (2,−1) never matches. On the other three blocks the only compatible orientation is a row-bit XOR a column-bit pattern. This upgrades the [zero-defect balanced sandwich test](https://github.com/eliottcassidy2000/abstract-structures/blob/652ce09c17dbec86475a9ce98fefc39402ab68b5/abstract-concepts/tournament-selector-balanced-sandwich-mod-four-eight.md) to a marked sparse-error dictionary.

## Proof

With t<min(a,b) missed arcs there is a fully matched vertex on each shore, since fewer than a and fewer than b misses cannot touch every vertex on either side. Their labels are adjacent; normalize them to 0 and 1, allowing coordinate reversal (which reverses the sign convention equally on every edge). Every vertex on the first shore must match the label-1 vertex, hence has label 0 or 2. Every vertex on the other shore must match label 0, hence has label 1 or −1. Among the four possible pairs only 2 and −1 are not adjacent mod m. The three compatible signs, using the unreversed convention, are + for (0,1), − for (0,−1), − for (2,1). Completing the fourth sign with + makes the XOR layout. Thus every failure is either inside the one impossible rectangle or an orientation error elsewhere. Conversely any two marked subsets X,Y define these potentials, with all arcs in X×Y missed regardless of sign.

## A quantitative mod-4-to-mod-8 jump on a named cut

Suppose the fixed cut is mod-4 saturated, and write the crossing orientations as one exact XOR layout. Let r and s be the smaller sizes of the two row-bit and the two column-bit classes. Then for any even m≥6 the fixed-cut missed-arc count d_m obeys

    min(rs,min(a,b)) ≤ d_m ≤ rs.

In particular if rs<min(a,b), the loss is **exactly rs**, not just a yes/no ceiling drop. The upper bound comes from taking the smallest quadrant as the impossible rectangle. For the lower bound, an optimum with d_m<min(a,b) has the normal form above. The XOR completion associated with it differs from the observed XOR layout at at most d_m entries: every disagreement is a miss, including any disagreement in the impossible rectangle. Two distinct XOR layouts have Hamming distance at least min(a,b). Indeed their difference has weight i(b−j)+(a−i)j when i rows and j columns are flipped. If 0<i<a, the minimum over j is b min(i,a−i)≥b; if i=0 or a, every nonzero possibility costs at least a. Thus below the threshold the completed layout is the original one. Its impossible quadrant has size at least rs. For d_m≥min(a,b) the lower bound is automatic.

For example, a balanced XOR cut with one exceptional row and one exceptional column drops by exactly one; with two of each it drops by four whenever both shores exceed four. These are fixed-cut statements, not an assertion that a different tournament cut cannot match more arcs. The test concerns the finite selector model, not integral descent.
