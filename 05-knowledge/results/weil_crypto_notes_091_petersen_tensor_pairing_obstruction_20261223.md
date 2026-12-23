# Petersen global frame cannot have fewer than three exceptional tensor row pairs

Ordered session 091. [Pinned heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000091-monotone-attacks-early-warning/README.md). Independent pure sign-frame theory.

The order-65 global extension from session 090 needs 26×20 sign frame W=[W_+ W_-], ten columns per shore. Each shore has Gram diagonal26 and off-diagonal ±2; cross Gram zero. Prove a genuine obstruction to the tempting 13×2 tensor construction:

**For every partition of the 26 rows into 13 pairs, at least three pairs fail the following condition:** their plus-shore subvectors are proportional by a sign and the minus-shore subvectors proportional by the opposite sign. Call a satisfying pair good; these are exactly the pairs whose cross Gram contribution cancels internally.

## Unbalanced Gram triangles are forced in both shores

Divide each within-shore Gram by two and call it G. Its off-diagonals are signs. In the plus shore, an R edge has sign equal to its signed Petersen edge, and a nonedge has sign minus the product along its unique two-edge path. In the minus shore, edges have negated sign, and nonedges the same formula. Every induced two-edge Petersen path therefore gives a triangle of signs with product −1. Neither G can be switched into the all-positive off-diagonal sign pattern.

For any odd number 13 of sign rows, if pairwise dot products are ±1, their signs must factor as t_i t_j with t_i the parity sign of column i (because a dot product is 13 minus twice Hamming distance, and mod4 determines ±1). Hence neither shore can consist of proportional paired rows throughout.

## Zero, one or two bad pairs are impossible

If every pair good, choose row signs so the plus shore repeats and minus negates; dividing each Gram by two gives length-13 sign columns with dot products ±1, contradiction.

Assume at most two pairs bad. Good pairs contribute zero cross Gram. Thus on the union of bad rows the plus and minus column spans are orthogonal.

For either shore choose the first row in each pair as a reference. The second-to-first columnwise ratios define flip bits per pair. On good pairs the flip bit is constant across all columns. For columns i,j the half-Gram is

g_ij = Σ_{p=1}^{13} a_{pi}a_{pj} − Σ_{p in diff(i,j)} a_{pi}a_{pj},

where diff contains pairs where the flip bits differ (the two products then cancel). Since g_ij=±1 and the first sum is odd, |diff(i,j)| must be even. On the bad pairs, if there is at most one, all columns have the same flip pattern. That makes all pairs proportional for the shore and leads to the length-13 contradiction.

So there must be exactly two bad pairs. The flip patterns in each shore have identical parity and at most two distinct values; both must actually occur. The four-row column vectors for these two different patterns lie in two orthogonal two-dimensional subspaces (each pair's contribution cancels in their mutual inner product). Each pattern class spans at least one dimension. The two shores themselves are orthogonal on these four rows; therefore both shore spans have dimension exactly two, and each pattern class in either shore spans precisely one dimension.

Within a pattern class g_ij equals the 13-row reference dot product, so g_ij=t_i t_j, with t_i its column parity sign. Across the two classes diff consists of both bad pairs. Their reference coordinates are proportional within each class, so the correction (sum of the two reference pair products) is, modulo 4, a fixed 0 or 2 across all cross-class comparisons. Thus g_ij=t_i t_j times one fixed cross-class sign. Flipping one class if necessary gives all signs positive. This contradicts the forced unbalanced induced-path triangle in either shore.

Hence at least three bad row pairs. QED.

## Scope and connections

The obstruction holds for ANY pairing of the outside rows and ANY signs of the two Petersen shore graphs. It does not assume a particular local Q block or a particular ordering of the 26 vertices. It rules out the naive Kronecker frame and every repair affecting only one or two tensor row pairs. The general 26×20 frame can still exist.

This joins the past degree-two versus degree-three Moore transition, the two-branch signed Ferrers gluing and the tournament three-cycle sign witness. It also makes the absolute-shtuka tensor local/global analogy precise: orthogonality after pairing does not suffice for Gram realization. Peer context: signed-column support and conference deck cut bounds.
