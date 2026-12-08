# The four-class crossing switch inside the 17-path repair

Start from the [six-vertex seam](https://github.com/eliottcassidy2000/math/blob/b72181e74775acc9c9fa995b0cfdc76b93e7fd4a/05-knowledge/results/17_fano_cube_doubled_seam_20261208/README.md) on 0,...,5 with only 5→0 backward. Switch x reverses {0,3}, switch y reverses {4,5}. These arcs are disjoint. Keep the card {0,3,4,5}. The exact table is:

| y | x=0 card | x=1 card | Six-vertex counts | x gain, loss |
|--:|--|--|--|--|
| 0 | strong, H=5 | triangle below a source, H=3 | 17 → 19 | 4, 2 |
| 1 | triangle above a sink, H=3 | transitive, H=1 | 9 → 11 | 3, 1 |

Read the square from its transitive corner: the local order is (3,5,0,4) and the two switched arcs are the crossing pairs of positions (1,3) and (2,4). This is the unique two-switch pattern up to relabeling whose square has all four isomorphism types: starting at the transitive corner, flipping a consecutive pair keeps the transitive type. Flipping either distance-two pair gives a directed triangle with a sink or a source. Flipping the distance-three pair gives the strong type and, combined with either distance-two flip, still gives the strong type (sorted outdegrees (1,1,2,2)). Thus a four-class square must use the two distance-two pairs, which indeed finish in the strong type.

## All-order lift

Let the forward order be 0,...,n−1, n≥5, with fixed backward arc (n−1)→0. Switch x reverses {0,n−3}; switch y reverses {n−2,n−1}. The same four-card pattern survives on those four distinguished vertices.

At y=0 the x-gain is 2^(n−4): choose the subset of 1,...,n−4 before the new backward arc (n−3)→0, then read the remaining vertices in increasing order. Such a path cannot also use (n−1)→0 (same head). The x-loss is 2: to use 0→n−3, the old backward jump must be followed immediately by n−3, so the lower interior vertices are already used and n−2 has precisely two choices.

At y=1 the vertex n−2 becomes a sink, so all paths end with it. Removing that sink leaves the same forward-order calculation on n−1 vertices, but n−3 is now the final interior position. Exactly one gain word cannot be lifted: the all-before subset would require the absent arc 0→n−1. Precisely one loss word also disappears (the one that had put n−2 before the old backward jump). Thus both the gain and loss drop by one. The net x-move stays 2^(n−4)−2, while the y-move shifts the baseline from 1+2^(n−2) to 1+2^(n−3). In particular, the mixed Boolean difference of H vanishes, but the separate path-language responses are not constant. Only n=6 gives +2 in this lift; n=5 gives zero with the same four card types.

## How far does the cardinality equivalence go?

It is the same four-class switch **literally realized inside** the six-vertex repair, not an equivalence of the numerical invariants. More sharply, with the same initial six-vertex board and x move, use y={2,4}: again all four card types, and the x-steps are 17→19 and 27→29, but gains/losses are now (4,2) and (5,3). Use y={1,4}: same four card types, but steps 17→19 and 37→37, with (7,7) in the second row. Therefore the class square determines neither the lift's mixed difference nor the path budget. What makes the first lift reusable is the exact paired deletion of a gain and a loss. The count-21 union at y=0 remains a doubled-edge digraph, not a legal tournament corner.

Run `node replay.js` to verify the exact path words and score multisets (which distinguish the four classes at order four).
