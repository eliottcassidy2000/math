# Exactly six aligned comparisons repair the 32-site matched Gray panel in two batches

Use two matched reflected Gray cycles on 16 sites each. The initial panel reads their 32 edges. A valid pair of cycle transcripts can use a majority of three distinct matching edges for relative sign, since the lie is still available; if one cycle fails, the lie has already been spent and its location is one of the 16 edges. The [aligned first-round parity obstruction](https://github.com/eliottcassidy2000/math/blob/31a75d20ef49f6383d45a66340ac7b10cd8bc6f9/research/gilbreath-gray-balanced-first-batch-strict-parity-surcharge.md) proves that five repair cells cannot suffice in two batches. The following bank attains six, with no rereads.

Number each layer's vertices by Gray order, so position i means the binary label i XOR (i shifted right by one). Number edge i from i to i+1 mod 16. Read the two matching edges at positions 0 and 8. After subtracting the known baseline, their XOR says whether the faulty edge is in positions 0–7 or 8–15; a single matching result fixes the relative sign for each candidate.

Read the following four within-faulty-layer chords in the last batch:

| Fault position | Chords in Gray positions |
|---|---|
| 0–7 | (1,6), (0,3), (2,5), (4,7) |
| 8–15 | (9,14), (4,11), (10,13), (12,15) |

Each chord joins labels differing in one bit, and none is a cycle edge. A chord (a,b) tests the interval a≤i<b, up to a known baseline. In increasing order of the eight possible fault positions, **both** banks give exactly the words 0100, 1100, 1110, 1010, 1011, 1001, 0001, 0000. They form an eight-cycle in the four-bit cube: the branch with 8–15 uses one crossing chord (4,11) to preserve the same signature order. The remainder of the unknown parity tape is then recovered from the corrected first transcript and either matching read.

The exact worst-case total is **38 reads** for this prescribed first panel, with two repair batches after it. The result does not optimize the first panel, and it recovers parity rather than heights.
