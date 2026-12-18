# At 143 progressions, the named reserve requires clock sizes 47,48,48

Extend the [named-reserve upper bound of 143](./tournament-31-named-reserve-146-excluded-by-charge-and-four-cycle.md). If 143 is attained, the three progression counts must be **47,48,48**, in some rotation. In particular every clock must give up at least two blocks. At the signature-inventory level exactly **225 candidates per rotation** remain after the scalar and two signed-closure tests. No physical placement is asserted.

## Compress each fork to its port without losing the vertex boundary

Every named legal triangle has type XXY, YYZ, or ZZX. Call its singleton-colored edge its port. Its other two edges form a path and have the same mod-two vertex boundary as the port. Let P_X,P_Y,P_Z denote the graphs of the ports of singleton colors X,Y,Z. In a putative completion, all mixed edges in clock X must have even vertex degrees: the full clock and all progression triangles have even degrees. Since the edges of color X comprise its incoming ports P_X and paths with the boundary of outgoing ports P_Y, this gives ∂P_X=∂P_Y. Cyclically, all three port boundaries must agree.

The length list of any even-degree edge graph on the physical board admits signs making its total displacement zero mod 31: orient a cycle decomposition and sum its steps. Thus two distinct tests apply. First, the lengths of all mixed edges of each clock must have such signs. Second, the combined length list of any **two port graphs** must have such signs, by their equal boundary. This second test legitimately mixes clocks while retaining the physical statement that the compressed boundary is the same.

## Exact scalar-plus-closure census

At 143 progressions there are twelve mixed triangles. Enumerate multisets of twelve of the fifteen named legal signatures. Deficiency r_i=50−k_i on clock i gives 5+3r_i mixed edges there, and the layer weights 1,−2,4,−8,16 require total 11 mod 33 in each clock as before. Afterward use a 31-bit signed sum support for each required closure: adding a step d rotates the reachable residue set by +d and −d. A successful closure must contain residue zero.

| Deficiency profile (and its three rotations) | Pass scalar checks, each rotation | Also each clock's closure | Also all port-pair closures |
|---|---:|---:|---:|
| (0,3,4) | 330 | 30 | 0 |
| (1,1,5) | 225 | 100 | 0 |
| (2,2,3) | 275 | 275 | 225 |

No other profiles pass the scalar checks. The fifteen signatures used by the [standalone replay](tournament-31-named-143-progression-port-boundary-filter-replay.js) are exactly the named reserve's legal signatures, and the replay counts multisets rather than placements. For a surviving (2,2,3) profile, the three directed mixed types have counts (3,4,5) in the corresponding orientation. Port boundaries thus compare graphs of sizes three, four, and five rather than all twelve mixed triangles at once. The tests are necessary, not sufficient; attaining 143 remains open.
